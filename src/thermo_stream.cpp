// SPDX-License-Identifier: Apache-2.0
#include "thermo_stream_detail.hpp"
#include "supersonic_recover_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
namespace {
double kinetic(const GasFace& q) {
  const auto u=q.velocity;
  return .5*q.density*(u.x*u.x+u.y*u.y+u.z*u.z);
}

// Integrate over disjoint subvolumes using the original absolute enthalpy
// references. The Jacobian d(rho e)/dp at fixed masses and volumes is
// sum(alpha_j cv_j/R_j). The acoustic compliance is sum(alpha_j/gamma_j).
bool evaluate(const ThermodynamicsPlan& plan,const StreamPair& feed,StreamState& s,
              GasFace& q,double& energy,double& slope) {
  double compliance{};
  q.temperature_k=energy=slope=0.;
  for(int j=0;j<2;++j) {
    const auto& f=feed[j];
    const double a=s.volume[j],t=s.temp[j];
    s.weight[j]=0.;
    if(!a) continue;
    double h{},cp{},r{};
    if(!plan.mixture_enthalpy(t,{f.y.data(),f.y.size()},h,cp,r) || !(cp>r && r>0.))
      return false;
    energy+=s.mass[j]*(h-r*t);
    slope+=a*((cp-r)/r);
    q.temperature_k+=a*t;
    s.weight[j]=a*((cp-r)/cp);
    compliance+=s.weight[j];
  }
  if(!(compliance>0. && compliance<1.) || !std::isfinite(energy)) return false;
  for(double& w:s.weight) w/=compliance;
  q.gamma=1./compliance;
  q.sound_speed=std::sqrt(q.gamma*q.pressure_pa/q.density);
  return q.sound_speed>0. && std::isfinite(q.sound_speed);
}
}  // namespace

bool stream_fractions(Span<double> y) noexcept {
  // Summing partial masses before division can reject a valid zero
  // remainder. Apply the same roundoff rule as single-temperature recovery.
  double sum{};
  for(std::size_t k=0;k<y.size;++k) {
    const double value=y.data[k];
    if(!(value>=0. && value<=1.)) return false;
    sum+=value;
  }
  if(sum<=1.) return true;
  if(!point::close_remainder(y)) return false;
  sum=0.;
  for(std::size_t k=0;k<y.size;++k) sum+=y.data[k];
  return sum<=1.;
}

bool stream_pressure(const ThermodynamicsPlan& plan,const StreamPair& feed,StreamState& s,
                     GasFace& q) noexcept {
  const double target=q.energy_density-kinetic(q);
  if(!(q.density>0.) || !std::isfinite(target)) return false;
  double scale[2]{},constant{},slope{},low{},high=std::numeric_limits<double>::max();
  for(int j=0;j<2;++j) {
    const double a=s.volume[j],m=s.mass[j];
    if(!a && !m) {s.temp[j]=0.;continue;}
    if(!(a>0. && m>0.)) return false;
    const auto& f=feed[j];
    scale[j]=(a/m)/f.gas_constant;
    low=std::max(low,plan.minimum_temperature()/scale[j]);
    high=std::min(high,plan.maximum_temperature()/scale[j]);
    constant+=m*f.offset;
    slope+=a*(f.cv/f.gas_constant);
  }
  if(!(low>0. && low<=high && slope>0.)) return false;
  double p=std::clamp((target-constant)/slope,low,high);
  for(int iteration=0;iteration<64;++iteration) {
    q.pressure_pa=p;
    for(int j=0;j<2;++j) if(s.volume[j])
      s.temp[j]=std::clamp(p*scale[j],plan.minimum_temperature(),plan.maximum_temperature());
    double energy{};
    if(!evaluate(plan,feed,s,q,energy,slope)) return false;
    const double residual=energy-target;
    if(std::abs(residual)<=32.*std::numeric_limits<double>::epsilon()*
        std::max(std::abs(target),p*slope)) return true;
    if(residual>0.) high=p;
    else low=p;
    const double next=p-residual/slope;
    p=next>low && next<high?next:.5*(high+low);
  }
  return false;
}

bool stream_energy(const ThermodynamicsPlan& plan,const StreamPair& feed,StreamState& s,
                   GasFace& q,Span<double> fractions) noexcept {
  if(!(q.pressure_pa>0.)) return false;
  q.density=0.;
  for(int j=0;j<2;++j) {
    const double a=s.volume[j];
    if(a<0. || (a && !(s.temp[j]>0.))) return false;
    s.mass[j]=a?a*(q.pressure_pa/(s.temp[j]*feed[j].gas_constant)):0.;
    q.density+=s.mass[j];
  }
  if(!(q.density>0.)) return false;
  for(std::size_t k=0;k<fractions.size;++k)
    fractions.data[k]=(s.mass[0]*feed[0].y[k]+s.mass[1]*feed[1].y[k])/q.density;
  if(!stream_fractions(fractions)) return false;
  q.fractions={fractions.data,fractions.size};
  double energy{},slope{};
  if(!evaluate(plan,feed,s,q,energy,slope)) return false;
  q.energy_density=energy+kinetic(q);
  return std::isfinite(q.energy_density);
}
}  // namespace hundun::detail
