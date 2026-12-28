// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "pdf_recovery_detail.hpp"
#include "chem_coast_detail.hpp"
#include "turb_vreman_detail.hpp"
#include "pdf_gas_detail.hpp"

namespace hundun::detail {

// Mixture viscosity for the seven-species methane mechanism. Input is in
// kmol/kg. Normalize to mole fractions before applying Wilke's rule.
struct MixtureViscosity {
  using Values = std::array<float,7>;
  // CH4, O2, CO2, CO, H2O, H2, N2. Critical temperature [K], pressure [atm].
  static constexpr Values tc{190.7f,154.4f,304.2f,133.f,647.15f,33.3f,126.2f};
  static constexpr Values pc{45.8f,49.7f,72.9f,34.5f,218.4f,12.8f,33.5f};
  Values scale;
  std::array<Values,7> factor, ratio;

  explicit MixtureViscosity(const double* weight) {
    const float c = 1.f/std::sqrt(8.f);
    for (int i=0; i<7; ++i) {
      scale[i] = std::pow(tc[i],1.f/6.f)/(std::sqrt(float(weight[i]))*std::pow(pc[i],2.f/3.f));
      for (int j=0; j<7; ++j) {
        factor[i][j] = c*(1.f/std::sqrt(1.f+float(weight[i]/weight[j])));
        ratio[i][j] = std::pow(float(weight[j]/weight[i]),.25f);
      }
    }
  }

  float operator()(float temperature, const float* species) const {
    float total = 0.f;
    for (int i=0; i<7; ++i) total += species[i];
    if (!(total>0.f)) return -1.f;
    Values fraction, mu;
    for (int i=0; i<7; ++i) {
      fraction[i] = species[i]/total;
      const float t = temperature/tc[i];
      const float v = 4.610f*std::pow(t,.618f)-2.04f*std::exp(-.449f*t)
                     +1.94f*std::exp(-4.058f*t)+.1f;
      mu[i] = (v/scale[i])*1.e-7f;
    }
    float sum = 0.f;
    for (int i=0; i<7; ++i) {
      float den = 0.f;
      for (int j=0; j<7; ++j) {
        const float z = 1.f+std::sqrt(mu[i]/mu[j])*ratio[i][j];
        const float phi = factor[i][j]*(z*z);
        den += fraction[j]*phi;
      }
      sum += (fraction[i]*mu[i])/den;
    }
    return sum;
  }
};

template<class View>
bool refresh_viscosity(View& a, const double* weight) {
  const MixtureViscosity model(weight);
  const auto *temp = a.f("temp"), *mean = a.f("fsc");
  auto* visc = a.f("visc");
  float peak = 0.f, low = std::numeric_limits<float>::max();
  a.each([&](int p,int,int,int) {
    const float v = model(temp[p],mean+a.pdf.components*p);
    visc[p] = v;
    peak = std::max(peak,v);
    low = std::isfinite(v) ? std::min(low,v) : -1.f;
  });
  exchange_inner(a,visc);
  peak = a.maximum(peak);
  low = -a.maximum(-low);
  return low>0.f && std::isfinite(peak);
}

// Linked JL4 fuel through a plane immersed inlet normal to +y. The static
// external patch tables and the owner mask are supplied by the mesh view.
// Density is imposed on the current and midpoint levels only. The saved
// species moment is still the one from the preceding accepted step.
template<class View>
bool update_inlet(View& a, const double* weight, const PdfRecovery<JlSpecies::count,JlSpecies::fields>& model) {
  const float rate = *a.f("inlet_rate");
  const float temp = *a.f("inlet_temp");
  const float pressure = *a.f("inlet_pressure");
  if (!(rate>0.f && pressure>0.f && temp>0.f && weight[0]>0. && model.gas_constant>0.)) return false;
  // The physical-deck reader has already evaluated a blend from the NASA
  // table at inlet T,p. Old methane-only partition inputs carry T and p.
  const auto* blend = a.has("inlet_blend") ? a.f("inlet_blend") : nullptr;
  std::array<float,JlSpecies::count> methane{};
  const float* composition=blend ? blend : methane.data();
  float enth, den;
  if (blend) {
    enth=blend[a.pdf.species];
    den=blend[a.pdf.species+1];
  } else {
    const double mole = 1./weight[0];
    if (a.pdf.species!=JlSpecies::count) return false;
    methane[0]=float(mole);
    const double t = temp;
    const auto& fuel = model.table[0];
    const auto& c = t>fuel.split ? fuel.high : fuel.low;
    double h = t*(c[4]*mole)/5.;
    for (int j=4; j>0; --j) h = (c[j-1]*mole/double(j)+h)*t;
    enth = float(model.gas_constant*(h+c[5]*mole));
    den = float(double(pressure)/(model.gas_constant*t*mole));
  }
  const auto* owner = a.i("inlet");
  const auto g = flow_grid(a);
  float capacity = 0.f;
  a.each([&](int p,int,int,int) {
    if (!owner[p]) return;
    const float dx = .5f*g.spacing(p-1,2);
    const float dz = .5f*g.spacing(p-a.sz,2*a.sz);
    capacity += den*(dx*dz);
  });
  capacity = a.sum(capacity);
  if (!(capacity>0.f)) return false;
  const float velocity = rate/capacity;
  auto* imposed = a.f("start_gj");
  const bool feed_face=!a.fuel_patch.empty();
  if (feed_face) a.fuel_patch[1]=velocity;
  auto *f = a.f("f"), *previous_field = a.f("fold"), *mid = a.f("fbar");
  auto *rho = a.f("rho"), *bar = a.f("rhobar"), *temperature = a.f("temp");
  auto *pnow = a.f("p"), *pold = a.f("pold");
  auto *field_t = a.f("field_temperature"), *field_rho = a.f("field_density");
  if (a.conservative_pdf) a.inlet_kinetic.clear();
  a.each([&](int p,int,int,int) {
    if (!owner[p]) return;
    // Keep the prescribed flux separate from the incoming transport flux.
    if (!g.flag[p-a.sy]) {
      const float dx = .5f*g.spacing(p-1,2);
      const float dz = .5f*g.spacing(p-a.sz,2*a.sz);
      imposed[p] = den*velocity*dx*dz;
    }
    const auto set = [&](int i,float value) {
      const int cell = p+i*a.n;
      mid[cell] = previous_field[cell] = f[cell] = value;
    };
    if (a.conservative_pdf) {
      // The predictor replaces fold as well as f. Account for the actual
      // cell kinetic energy at the start of the step in the energy balance.
      double change = -double(velocity)*velocity;
      for (int j=0;j<3;++j) change+=double(f[p+j*a.n])*f[p+j*a.n];
      a.inlet_kinetic.emplace_back(p,.5*change);
    }
    set(0,0.f); set(1,velocity); set(2,0.f);
    // The scalar owner is a fluid cell. Preserve its thermodynamic
    // history when the inlet prescribes the mass crossing the lower face.
    if (feed_face) return;
    set(4,blend ? 1.f : 0.f); set(5,enth);
    if (a.compress_row()) pnow[p] = pold[p] = pressure;
    rho[p] = bar[p] = den;
    temperature[p] = temp;
    for (int j=0; j<a.pdf.groups; ++j) {
      field_t[a.pdf.groups*p+j] = temp;
      field_rho[a.pdf.groups*p+j] = den;
      const int offset=a.pdf.flow+a.pdf.components*j;
      for (int k=0; k<a.pdf.species; ++k) set(offset+k,composition[k]);
      set(offset+a.pdf.species,enth);
    }
  });
  return true;
}

// Advective CFL controls the next duration. Diffusion and Peclet numbers
// are diagnostics, with the local running maxima evaluated in i,j,k order.
template<class View>
bool flow_timestep(View& a) {
  const auto g = flow_grid(a);
  const float* flux[] = {a.f("gi"),a.f("gj"),a.f("gk")};
  const float* gamma = a.f("gam");
  float cour[3]{}, diff[3]{}, pec[3]{};
  for (int i=0; i<a.nx; ++i)
    for (int j=0; j<a.ny; ++j)
      for (int k=0; k<a.nz; ++k) {
        const int p = i+2+(j+2)*a.sy+(k+2)*a.sz;
        const float mass = g.density[p]*g.volume[p];
        for (int d=0; d<3; ++d) {
          const float y = std::max(std::abs(flux[d][p]),std::abs(flux[d][p+g.stride[d]]));
          cour[d] = std::max(cour[d],a.dt*std::abs(y/mass));
          const float nu = std::abs(g.metric[d][p]*gamma[p]/mass);
          diff[d] = std::max(diff[d],nu*a.dt);
          if (diff[d]>0.f) pec[d] = std::max(pec[d],cour[d]/diff[d]);
        }
      }
  for (int d=0; d<3; ++d) {
    cour[d] = a.maximum(cour[d]);
    diff[d] = a.maximum(diff[d]);
    pec[d] = a.maximum(pec[d]);
  }
  if (a.has("cou")) std::copy_n(cour,3,a.f("cou"));
  if (a.has("diffnum")) std::copy_n(diff,3,a.f("diffnum"));
  if (a.has("pec")) std::copy_n(pec,3,a.f("pec"));
  const float cfl = std::max({cour[0],cour[1],cour[2]});
  if (cfl>*a.f("cflmax") || (cfl<*a.f("cflmin") && *a.i("istep")>1)) {
    if (!(cfl>0.f)) return false;
    a.dt = *a.f("cfl_ok")*a.dt/cfl;
  }
  return a.dt>0.f && std::isfinite(a.dt);
}

// Evaluate the residual scales before resetting the auxiliary field.
template<class View>
void residual_scales(View& a) {
  auto* scale = a.f("rnorm");
  const auto *rho = a.f("rho"), *f = a.f("f");
  const float time = *a.f("rtime");
  for (int j=0; j<a.pdf.flow+a.pdf.scalars; ++j) {
    float norm = a.small;
    if (j==3) {
      a.each([&](int p,int,int,int) { norm += rho[p]*rho[p]; });
      const float sum = a.sum(norm);
      norm = sum/a.sum(float(a.nx*a.ny*a.nz));
    } else {
      const auto* x = f+j*a.n;
      a.each([&](int p,int,int,int) {
        const float y = rho[p]*x[p];
        norm = std::max(norm,y*y);
      });
      norm = a.maximum(norm);
    }
    scale[j] = norm;
  }
  const float speed = scale[0]+scale[1]+scale[2];
  scale[0] = scale[1] = scale[2] = speed;
  for (int j=0; j<a.pdf.flow+a.pdf.scalars; ++j) scale[j] = std::sqrt(scale[j])/time;
}

template<class View>
bool prepare_flow(View& a, const double* weight, const PdfRecovery<JlSpecies::count,JlSpecies::fields>& thermo,
                  PdfGas* phase=nullptr) {
  auto *f = a.f("f"), *previous_field = a.f("fold"), *mid = a.f("fbar");
  std::copy_n(f,6*a.n,previous_field);
  for (int p=0; p<6*a.n; ++p) mid[p] = .5f*(previous_field[p]+f[p]);
  std::copy_n(a.f("p"),a.n,a.f("pold"));
  std::copy_n(a.f("rho"),a.n,a.f("rhold"));
  if (!pressure_gradient(a) ||
      (!a.liquid && ((!a.shared && !update_inlet(a,weight,thermo)) ||
                     !(phase ? phase->viscosity(a) : refresh_viscosity(a,weight)))) ||
      !refresh_vreman(a)) return false;
  auto *gam = a.f("gam"), *eddy = a.f("gam_sgs"), *mu = a.f("visc");
  for (int p=0; p<a.n; ++p) gam[p] = eddy[p]+mu[p];
  exchange_inner(a,gam);
  if (!flow_timestep(a)) return false;
  residual_scales(a);
  std::copy_n(f+a.pdf.flow*a.n,a.pdf.scalars*a.n,previous_field+a.pdf.flow*a.n);
  for (int p=0; p<a.n; ++p) gam[p] = eddy[p]/.7f+mu[p]/.7f;
  exchange_inner(a,gam);
  const PdfLayout box{a.nx,a.ny,a.nz};
  const auto* saved = a.f("fsc");
  box.each(1,[&](const int*,int p,int) {
    for (int i=0; i<a.pdf.components; ++i)
      previous_field[(a.pdf.flow+i)*a.n+p] = f[(a.pdf.flow+i)*a.n+p] = saved[a.pdf.components*p+i];
  });
  return true;
}

}  // namespace hundun::detail
