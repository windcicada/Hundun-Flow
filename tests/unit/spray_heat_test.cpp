// SPDX-License-Identifier: Apache-2.0
#include "spray_properties_detail.hpp"
#include <cmath>

using namespace hundun::spray::detail;

int main() {
  using Kind = TemperatureCorrelationKind;
  LiquidAsset a;
  auto& p = a.pack;
  p.material_fingerprint=17;
  p.minimum_temperature_k=270.;
  p.maximum_temperature_k=550.;
  p.cp_j_per_kg_k={Kind::polynomial_cubic,290.,{2000.,1.,.001,.00001}};
  p.density_kg_per_m3={Kind::polynomial_cubic,300.,{800.,-.5,0.,0.}};
  p.surface_tension_n_per_m={Kind::critical_power,300.,{.0001,700.,1.,0.}};
  p.viscosity_pa_s={Kind::density_exponential,310.,{1.e-5,.1,2.e-5,.2}};
  p.saturation_pressure.kind=SaturationPressureCorrelationKind::kerosene_v1;
  auto& heat=p.phase_heat.emplace();
  heat.capacity=p.cp_j_per_kg_k;
  heat.vapor.temperature_switch_k=500.;
  heat.specific_gas_constant=300.;
  heat.vapor.low[0]=4.;
  heat.vapor.low[5]=2000.;
  heat.vapor.high=heat.vapor.low;
  a.reference_temperature_k=heat.reference_temperature=300.;
  a.reference_liquid_enthalpy_j_per_kg=heat.liquid_reference=-1.e5;
  LiquidPropertyService service(&p,1);
  const auto cp=[](double t) {
    const double x=t-290.;
    return 2000.+x+.001*x*x+.00001*x*x*x;
  };
  for (double t : {277.,300.,310.,490.,530.}) {
    // Simpson's rule independently integrates the cubic exactly.
    const double h=-1.e5+(t-300.)*(cp(300.)+4.*cp(.5*(300.+t))+cp(t))/6.;
    const auto s=service.evaluate({17,t});
    const auto q=evaluate_liquid_enthalpy(a,t);
    if(!q.available || !s.succeeded() || !s.absolute_enthalpy_j_per_kg ||
       q.liquid_enthalpy_j_per_kg!=*s.absolute_enthalpy_j_per_kg ||
       std::abs(q.liquid_enthalpy_j_per_kg-h)>2.e-10) return 1;
    double gap{}, slope{};
    if(!heat.latent(t,gap,slope) || s.properties.latent_heat_j_per_kg!=gap ||
       std::abs(gap-(1200.*t+6.e5-h))>5.e-10 ||
       std::abs(slope-(1200.-cp(t)))>1.e-11) return 2;
    const double rho=800.-.5*(t-300.), c=t<310.?1.:2.;
    const double mu=c*1.e-5*std::pow(rho,1./3.)*std::exp(.1*c*rho/t);
    if(std::abs(s.properties.viscosity_pa_s-mu)>1.e-18 ||
       std::abs(s.properties.surface_tension_n_per_m-.0001*(700.-t))>1.e-16) return 3;
  }
  return 0;
}
