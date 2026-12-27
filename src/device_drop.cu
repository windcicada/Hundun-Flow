// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_drop.cuh"
#include "breakup_sgs_detail.hpp"
#include "evap_layer_detail.hpp"

namespace hundun::detail::device::liquid {
namespace {
constexpr double kPi=3.14159265358979323846;
constexpr float kThreshold=10.f;

__device__ double volume(double diameter) {
  return kPi/6.*diameter*diameter*diameter;
}

// Preserve the original single precision inventory correlation, including
// the separate constant and reciprocal terms in the archived expression.
__device__ double density(float temperature) {
  return 1037.096f-.7233865f*temperature-9.255437f+3.f/(733.f-temperature);
}

struct ThermalState {
  double droplet_mass_kg,droplet_diameter_m,temperature_k,age_s;
};
struct Layer {
  ThermalState parcel;
  struct { double density_kg_per_m3,cp_j_per_kg_k,latent_heat_j_per_kg; } liquid_properties;
  double gas_temperature_k,gas_cp_j_per_kg_k,gas_dynamic_viscosity_pa_s;
  double prandtl_number,boiling_temperature_k,vapor_absolute_thermochemical_enthalpy_j_per_kg,duration_s;
};
struct Heating {
  ThermalState candidate_parcel;
  bool temperature_limited,complete_evaporation;
  double temperature_limit_energy_one_droplet_j,event_time_s,advanced_duration_s;
  double spalding_heat_number,layer_conductivity_w_per_m_k,nusselt_number;
  double diameter_squared_loss_rate_m2_per_s,convective_heat_transfer_w_per_k;
  double mean_evaporation_rate_one_droplet_kg_per_s,mean_liquid_enthalpy_rate_one_droplet_w;
};

__device__ bool heat(double dt,const Environment& e,Outcome& out,Change& change) {
  auto* p=out.parent.part;
  const double rho=density(p[5]),diameter=p[3]*1.e-6;
  change.weight=p[4];
  change.mass_before=volume(diameter)*change.weight*rho/change.weight;
  change.mass_after=change.mass_before;
  change.temperature_before=change.temperature_after=p[5];
  change.vapor_enthalpy=e.vapor_enthalpy;
  change.latent_heat=e.latent_heat;
  change.heat_capacity=e.heat_capacity;
  if (p[3]>kThreshold) {
    const Layer layer{{change.mass_before,diameter,p[5],0.},
        {rho,e.heat_capacity,e.latent_heat},e.temperature,e.gas_cp,e.film_viscosity,
        e.prandtl,e.boiling,e.vapor_enthalpy,dt};
    Heating result{};
    result.candidate_parcel=layer.parcel;
    double dm{},dh{};
    if (!spray::detail::layer::exchange(layer,result,kPi,dm,dh)) return false;
    change.mass_after=result.candidate_parcel.droplet_mass_kg;
    change.temperature_after=result.candidate_parcel.temperature_k;
    change.delta_mass=dm*change.weight;
    change.delta_enthalpy=dh*change.weight;
    p[5]=float(change.temperature_after);
    out.limited=result.temperature_limited;
    out.complete=result.complete_evaporation;
  }
  const double remaining=change.mass_after*change.weight;
  const double rho_end=density(p[5]);
  const double d=cbrt(6.*remaining/(change.weight*rho_end*kPi));
  p[3]=float(d*1.e6);
  p[20]=float(e.temperature);
  p[21]=float(rho_end*d*d/(18.*e.film_viscosity));
  if (p[3]<=kThreshold) {
    out.fate=Outcome::evaporated;
    change.removed=remaining;
  }
  return isfinite(p[3]) && isfinite(p[5]) && isfinite(p[21]);
}

struct History {
  double mean_dissipation_m2_per_s3,dissipation_age_s,mean_rate_per_s,rate_age_s;
  unsigned poisson_multiplier;
};
struct Breakup {
  History history;
  double droplet_diameter_m,relative_speed_m_per_s,gas_density_kg_per_m3,liquid_density_kg_per_m3;
  double surface_tension_n_per_m,gas_dynamic_viscosity_pa_s,dissipation_m2_per_s3,duration_s;
  double deterministic_time_coefficient,stochastic_coefficient;
  bool stochastic_enabled;
  double daughter_uniform_01;
};
struct Fragments {
  History candidate;
  bool rate_active,breakup_requested,kolmogorov_length_available;
  double weber_number,critical_diameter_m,kolmogorov_length_m,deterministic_rate_per_s;
  double stochastic_rate_per_s,minimum_diameter_ratio,maximum_diameter_ratio;
  double distribution_lambda,daughter_diameter_ratios[2];
};

__device__ double relative_speed(const Environment& e,const float* p) {
  const double x=e.velocity[0]-p[0],y=e.velocity[1]-p[1],z=e.velocity[2]-p[2];
  const double m=fmax(fabs(x),fmax(fabs(y),fabs(z)));
  if (!m) return 0.;
  const double a=x/m,b=y/m,c=z/m;
  return m*sqrt(a*a+b*b+c*c);
}

__device__ bool fragment(double dt,double stochastic,const Environment& e,
                         Outcome& out,Change& change) {
  auto* p=out.parent.part;
  if (!(p[11]>=0.f && p[11]<=7.f && floorf(p[11])==p[11])) return false;
  const Breakup b{{p[12],p[13],p[10],p[8],unsigned(p[11])},
      p[3]*1.e-6,relative_speed(e,p),e.density,density(p[5]),e.surface_tension,
      e.gas_viscosity,e.dissipation,dt,0.57735026918962576451,stochastic,true,e.uniform};
  Fragments result{};
  if (!spray::detail::fragment::evolve(b,result)) return false;
  p[8]=float(result.candidate.rate_age_s);
  p[9]=float(result.kolmogorov_length_m*1.e6);
  p[10]=float(result.candidate.mean_rate_per_s);
  p[12]=float(result.candidate.mean_dissipation_m2_per_s3);
  p[13]=float(result.candidate.dissipation_age_s);
  p[14]=float(result.weber_number);
  p[15]=float(result.deterministic_rate_per_s);
  p[16]=float(result.stochastic_rate_per_s);
  if (!result.breakup_requested) return true;
  out.fate=Outcome::broken;
  for (int child=0;child<2;++child) {
    const double d=b.droplet_diameter_m*result.daughter_diameter_ratios[child];
    const float um=float(d*1.e6);
    if (um<=kThreshold) {
      change.removed+=volume(d)*density(p[5])*p[4];
    } else {
      auto* row=out.daughter[out.count++];
      for (int j=0;j<3;++j) {
        row[j]=out.parent.position[j];
        row[3+j]=p[j];
      }
      row[6]=um;
      row[7]=p[4];
      row[8]=p[5];
      row[9]=float(out.parent.cell);
    }
  }
  return true;
}

__global__ void advance(double dt,double stochastic,const Parcel* parents,
                        const Environment* gas,int count,Outcome* trial,Change* changes,
                        unsigned* fault) {
  const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
  if (i>=count) return;
  const auto& e=gas[i];
  Outcome out{};
  out.parent=parents[i];
  auto* p=out.parent.part;
  if (!(out.parent.cell>0 && p[3]>0.f && p[4]>0.f && p[5]>43.f && p[5]<684.26 &&
        e.temperature>0. && e.gas_cp>0. && e.film_viscosity>0. && e.latent_heat>0. &&
        e.heat_capacity>0. && e.boiling>0. && e.prandtl>0. && e.surface_tension>0. &&
        e.density>0. && e.gas_viscosity>0. && e.dissipation>=0. && e.uniform>=0. && e.uniform<=1.)) {
    atomicOr(fault,1u);
    return;
  }
  Change x{};
  for (int j=0;j<3;++j) {
    x.before[j]=p[j];
    out.parent.position[j]=float(out.parent.position[j]+dt*double(p[j]));
    p[j]=x.after[j]=e.slip_velocity[j];
  }
  if (!heat(dt,e,out,x)) {
    atomicOr(fault,2u);
    return;
  }
  if (out.fate!=Outcome::evaporated && !fragment(dt,stochastic,e,out,x)) {
    atomicOr(fault,4u);
    return;
  }
  p[18]=p[19]=float(-(x.delta_mass-x.removed));
  trial[i]=out;
  changes[i]=x;
}
} // namespace

bool evolve(cudaStream_t stream,double dt,double stochastic,const Parcel* parents,
            const Environment* environment,int count,Outcome* trial,Change* changes,unsigned* fault) {
  if (!stream || !fault || count<0 || !(dt>0. && std::isfinite(dt)) ||
      !(stochastic>=0. && std::isfinite(stochastic)) ||
      (count && (!parents || !environment || !trial || !changes))) return false;
  if (cudaMemsetAsync(fault,0,sizeof(unsigned),stream)!=cudaSuccess) return false;
  if (!count) return true;
  advance<<<1+(count-1)/128,128,0,stream>>>(dt,stochastic,parents,environment,count,trial,changes,fault);
  return cudaGetLastError()==cudaSuccess;
}

} // namespace hundun::detail::device::liquid
