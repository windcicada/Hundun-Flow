// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "spray_coast_step_detail.hpp"

#include "io_coast_detail.hpp"
#include "spray_properties_detail.hpp"
#include "thermo_kerosene_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail::coast_drops {
namespace {
constexpr double kPi=3.14159265358979323846;
constexpr double kGas=8314.3f;
using Vec = std::array<double,3>;

double volume(double diameter) { return kPi/6.*diameter*diameter*diameter; }

double cp(const PdfSpecies& s, double t) {
  const auto& a=t>s.split ? s.high : s.low;
  return kGas*(a[0]+t*(a[1]+t*(a[2]+t*(a[3]+t*a[4]))));
}

double enthalpy(const PdfSpecies& s, double t) {
  const auto& a=t>s.split ? s.high : s.low;
  double h=t*a[4]/5.;
  for (int k=4;k>0;--k) h=(a[k-1]/k+h)*t;
  return kGas*(h+a[5]);
}

double speed(const Vec& u, const std::array<float,22>& p) {
  return std::hypot(u[0]-p[0],u[1]-p[1],u[2]-p[2]);
}

// The film uses the actual JANAF table and pressure, without a surrogate
// methane material, Cantera reference-state shift, or posterior correction.
struct Material {
  const CoastKerosene& gas;
  const PdfRecovery<7,4> thermal;
  const double pressure;
  const int vapor;
  const double cp0;
  Material(const CoastKerosene& m, double p)
      : gas(m), thermal(m.recovery<4>()), pressure(p), vapor(m.vapor()),
        cp0(cp(thermal.table[vapor],298.15f)) {}

  void film(spray::detail::ThickExchangeInput& x, double t, double mu,
            const CoastKerosene::Tuple& q) const {
    const auto& parcel=x.parcel;
    const double td=parcel.temperature_k;
    const auto phase=spray::detail::evaluate_kerosene_phase(td,pressure,td);
    if (!phase.available) throw std::runtime_error("kerosene phase state");
    const auto& row=thermal.table[vapor];
    const double mass=gas.weight()[vapor];
    const double mu_v=kerosene_vapor_viscosity(td);
    const double k_v=6.953965e-3*(cp0-1.518602e6/td-2.132759e4)*mu_v;
    const double xs=phase.saturation_pressure_pa/pressure;
    const double mu_s=xs*mu_v+(1-xs)*mu*std::sqrt(td/t);
    const double tf=td+(t-td)/3.;
    for (std::size_t j=0; j<q.size(); ++j) x.gas_cp_j_per_kg_k+=cp(thermal.table[j],tf)*q[j];
    x.gas_dynamic_viscosity_pa_s=mu_s+(mu-mu_s)/3.;
    x.prandtl_number=cp(row,td)*mu_v/(mass*k_v);
    x.gas_temperature_k=t;
    x.boiling_temperature_k=phase.boiling_temperature_k;
    x.vapor_absolute_thermochemical_enthalpy_j_per_kg=enthalpy(row,td)/mass;
    auto& l=x.liquid_properties;
    l.density_kg_per_m3=liquid_density(float(td));
    l.cp_j_per_kg_k=phase.liquid_cp_j_per_kg_k;
    l.latent_heat_j_per_kg=phase.latent_heat_j_per_kg;
    l.saturation_pressure_pa=phase.saturation_pressure_pa;
    l.surface_tension_n_per_m=1.550388e-5*std::pow(684.26-td,1.222222);
  }
};

struct Cell {
  Vec velocity{};
  CoastKerosene::Tuple moles{};
  double rho{}, mu{}, t{}, q{}, eps{}, length{};
};

struct GasFields {
  int stride, first, components, fields;
  const float *f, *rho, *temp, *visc, *q, *eps;
  const int* fluid;
  explicit GasFields(CoastBlock& a)
      : stride(a.n), first(a.pdf.first_physical()), components(a.pdf.components),
        fields(a.pdf.fields), f(a.f("f")), rho(a.f("rho")), temp(a.f("temp")),
        visc(a.f("visc")), q(a.f("q")), eps(a.f("eps")), fluid(a.i("imbflag")) {}

  Cell owner(int p, float volume_m3) const {
    Cell c;
    c.length=std::cbrt(std::abs(double(volume_m3)));
    if (fluid[p]!=1 || !(rho[p]>0 && visc[p]>0 && temp[p]>0 && c.length>0))
      throw std::runtime_error("invalid droplet gas cell "+std::to_string(p));
    for (int j=0;j<fields;++j) {
      const float* field=f+(first+j*components)*stride+p;
      for (int i=0;i<components-1;++i) c.moles[i]+=std::max(0.f,field[i*stride])/fields;
    }
    return c;
  }

  // Each vertex is the average of its eight surrounding cell centers.
  // Composing that average with trilinear interpolation gives the tensor
  // weights [(1-x)/2, 1/2, x/2] for the three neighbors along each axis.
  // Composition and source deposition use the owner cell.
  Cell sample(const CoastGrid& grid, int p, const Vec& logical, Cell c) const {
    std::array<Vec,3> w;
    for (int j=0;j<3;++j) w[j]={.5*(1.-logical[j]),.5,.5*logical[j]};
    for (int k=0;k<3;++k) for (int j=0;j<3;++j) for (int i=0;i<3;++i) {
      const double weight=w[0][i]*w[1][j]*w[2][k];
      if (weight==0.) continue;
      const int v=p+(i-1)+(j-1)*grid.sy()+(k-1)*grid.sz();
      for (int d=0;d<3;++d) c.velocity[d]+=weight*f[d*stride+v];
      c.rho+=weight*rho[v];
      c.mu+=weight*visc[v];
      c.t+=weight*temp[v];
      c.q+=weight*q[v];
      c.eps+=weight*eps[v];
    }
    if (!(c.q>=0 && c.eps>=0 && c.rho>0 && c.mu>0 && c.t>0))
      throw std::runtime_error("invalid sampled gas at "+std::to_string(p));
    return c;
  }
};

// Implicit liquid slip, sampled on the incoming gas. The stochastic
// impulse is accounted for separately from the deterministic drag.
void drift(Drop& d, const Cell& c, const spray::detail::ThickExchangeInput& x,
             const CoastSprayPlan& plan, ParcelStream& random,
             Vec& drag) {
  const auto& old=x.parcel;
  const double dt=x.duration_s, diameter=old.droplet_diameter_m;
  const double slip=speed(c.velocity,d.data);
  const double density=x.liquid_properties.density_kg_per_m3;
  const double re=c.rho*slip*diameter/c.mu;
  double tau=density*diameter*diameter/(18.*c.mu);
  if (re>0) {
    double cd=re>1000 ? .424 : 24./re*(1.+std::pow(re,2./3.)/6.);
    const double we=c.rho*slip*slip*diameter/x.liquid_properties.surface_tension_n_per_m;
    if (cd<2.) cd+=(2.-cd)*std::min(1.,we/40.);
    tau=4.*density*diameter/(3.*c.rho*cd*slip);
  }
  const double stochastic=c.q>0 ? std::sqrt(plan.c0*c.q*dt/
      (tau*std::pow(tau*std::sqrt(c.q)/c.length,.6))) : 0.;
  const double deriv=old.droplet_mass_kg*old.multiplicity/tau;
  for (int j=0;j<3;++j) {
    const double u=old.velocity_m_per_s[j];
    d.position[j]=float(old.position_m[j]+dt*u);
    const double predicted=(u+c.velocity[j]*dt/tau)/(1.+dt/tau);
    const double deviate=c.q>0 ? std::clamp(random.normal(),-3.f,3.f) : 0.f;
    d.data[j]=float(predicted+stochastic*deviate/(1.+dt/tau));
    drag[j]=deriv*(c.velocity[j]-predicted);
  }
}

bool fragment(Drop& d, const Cell& c, const CoastSprayPlan& plan,
              const spray::detail::ThickExchangeInput& x, ParcelStream& random,
              CoastSprayState& next, double& vanished_kg) {
  auto& p=d.data;
  spray::SgsBreakupInput b;
  if (!(p[11]>=0 && p[11]<=7 && std::floor(p[11])==p[11]))
    throw std::runtime_error("invalid native breakup clock");
  b.history={p[12],p[13],p[10],p[8],std::uint8_t(p[11])};
  b.droplet_diameter_m=p[3]*1.e-6;
  b.relative_speed_m_per_s=speed(c.velocity,p);
  b.gas_density_kg_per_m3=c.rho;
  b.liquid_density_kg_per_m3=liquid_density(p[5]);
  b.surface_tension_n_per_m=x.liquid_properties.surface_tension_n_per_m;
  b.gas_dynamic_viscosity_pa_s=c.mu;
  b.dissipation_m2_per_s3=c.eps;
  b.duration_s=x.duration_s;
  b.stochastic_coefficient=plan.csb;
  // Only an accepted breakup consumes a daughter draw.
  auto trial=random;
  b.daughter_uniform_01=trial.uniform();
  const auto y=spray::evaluate_sgs_breakup(b);
  if (!y.succeeded()) throw std::runtime_error("SGS breakup state");
  p[8]=float(y.candidate.rate_age_s);
  p[9]=float(y.kolmogorov_length_m*1.e6);
  p[10]=float(y.candidate.mean_rate_per_s);
  p[12]=float(y.candidate.mean_dissipation_m2_per_s3);
  p[13]=float(y.candidate.dissipation_age_s);
  p[14]=float(y.weber_number);
  p[15]=float(y.deterministic_rate_per_s);
  p[16]=float(y.stochastic_rate_per_s);
  if (!y.breakup_requested) return false;
  random=trial;
  for (double ratio:y.daughter_diameter_ratios) {
    const double diameter=b.droplet_diameter_m*ratio;
    if (float(diameter*1.e6)<=vanish_um) {
      vanished_kg+=volume(diameter)*liquid_density(p[5])*p[4];
      continue;
    }
    next.daughters.push_back({d.position[0],d.position[1],d.position[2],p[0],p[1],p[2],
                              float(diameter*1.e6),p[4],p[5],float(d.cell)});
  }
  return true;
}
}  // namespace

// The archived COAST kerosene executable evaluates the literal expression
// "-9.255437+03/(733-T)" in single precision. It is not the published
// Rachner correlation used by the general material provider. Keep this
// interpretation local to the native liquid inventory and its exchange.
double liquid_density(float t) {
  return 1037.096f-.7233865f*t-9.255437f+3.f/(733.f-t);
}

double mass(const Drop& d) {
  const auto& p=d.data;
  const double m=volume(p[3]*1.e-6)*p[4]*liquid_density(p[5]);
  if (!(p[3]>0 && p[4]>0 && p[5]>43 && p[5]<684.26 && m>0 && std::isfinite(m)))
    throw std::runtime_error("invalid liquid drop state");
  return m;
}

void move(CoastBlock& a, const CoastGrid& grid, const CoastSprayPlan& plan,
          const CoastKerosene& gas, double pressure_pa, const std::vector<Drop>& drops,ParcelStream& random,
          CoastSprayState& next, CoastSprayReport& local, std::vector<Transfer>& transfer) {
  if (drops.empty()) return;
  const GasFields fields(a);
  const Material material(gas,pressure_pa);
  const double dt=a.dt;
  const int nx=a.nx+2, ny=a.ny+2;
  auto keep=[&](const Drop& d) {
    next.cell.push_back(d.cell);
    next.index.push_back(int(next.cell.size()));
    next.position_m.push_back(d.position);
    next.part.push_back(d.data);
    ++next.offsets[d.cell];
    const double kg=mass(d);
    local.final_kg+=kg;
    local.liquid.observe(CoastLiquidBudget::final,kg,d.data.data());
  };
  int previous=-1;
  Cell owner;
  for (std::size_t i=0;i<drops.size();++i) {
    auto d=drops[i];
    const int u=d.cell-1;
    const int ix=u%nx, iy=(u/nx)%ny, iz=u/(nx*ny);
    if (!ix || ix>a.nx || !iy || iy>a.ny || !iz || iz>a.nz) {
      // No interpolation, evaporation or stochastic draws for a parcel
      // outside the owned cell range. Its full liquid state survives.
      keep(d);
      ++local.parked;
      continue;
    }
    const int v=grid.offset(1+ix,1+iy,1+iz);
    if (previous!=u) {
      owner=fields.owner(v,grid.jacobian[v]);
      previous=u;
      transfer.push_back({u});
    }
    const auto c=fields.sample(grid,v,d.logical,owner);
    auto& p=d.data;
    spray::ParcelRandomAddress draw{0,std::uint64_t(next.history.spray_step),
                                    std::uint64_t(a.rank),i,
                                    spray::ParcelRandomPurpose::injection_direction};
    spray::detail::ThickExchangeInput x;
    auto& old=x.parcel;
    old.id=spray::make_stable_parcel_id(draw);
    old.liquid_material_fingerprint=1; // Only the admitted kerosene phase.
    old.owner_global_cell=(std::uint64_t(a.rank)<<32)|std::uint64_t(v);
    old.droplet_diameter_m=p[3]*1.e-6;
    old.temperature_k=p[5];
    old.multiplicity=p[4];
    old.droplet_mass_kg=mass(d)/p[4];
    for (int j=0;j<3;++j) {
      old.position_m[j]=d.position[j];
      old.velocity_m_per_s[j]=p[j];
    }
    x.duration_s=dt;
    // The acoustic carrier receives all of this parcel's heat and mass
    // in the owner cell. Use its temperature for the thermal driving force
    // so a warmer neighbour cannot evaporate fuel at that cell's expense.
    const double gas_t=a.acoustic ? fields.temp[v] : c.t;
    material.film(x,gas_t,c.mu,c.moles);
    Vec drag{};
    drift(d,c,x,plan,random,drag);
    // The native caller transfers a sub-threshold injected drop directly.
    // Above the threshold, THICK_EX advances mass and temperature first.
    double end_temperature=old.temperature_k;
    double remaining=old.droplet_mass_kg*old.multiplicity, dm=0., dh=0.;
    if (p[3]>vanish_um) {
      // The stochastic evaporation stage precedes THICK_EX. Its unused
      // draw still advances the stream for the next breakup.
      (void)random.normal();
      const auto y=spray::detail::evaluate_thick_exchange(x);
      if (!y.succeeded()) throw std::runtime_error("THICK_EX state at cell "+std::to_string(v));
      end_temperature=y.candidate_parcel.temperature_k;
      p[5]=float(end_temperature);
      remaining=y.candidate_parcel.droplet_mass_kg*old.multiplicity;
      dm=y.exchange.parcel_liquid_mass_delta_kg;
      dh=y.exchange.parcel_thermochemical_enthalpy_delta_j;
    }
    const double density=liquid_density(p[5]);
    const double diameter=std::cbrt(6.*remaining/(old.multiplicity*density*kPi));
    p[3]=float(diameter*1.e6);
    p[20]=float(gas_t);
    p[21]=float(density*diameter*diameter/(18.*x.gas_dynamic_viscosity_pa_s));
    double vanished=0;
    bool retain=false;
    if (p[3]<=vanish_um) {
      vanished=remaining;
      ++local.evaporated;
    } else if (fragment(d,c,plan,x,random,next,vanished)) ++local.breakups;
    else retain=true;
    dm-=vanished;
    const double h_liquid=x.vapor_absolute_thermochemical_enthalpy_j_per_kg
        -x.liquid_properties.latent_heat_j_per_kg
        +x.liquid_properties.cp_j_per_kg_k*(end_temperature-old.temperature_k);
    dh-=vanished*h_liquid;
    p[18]=p[19]=float(-dm);
    // THICK_EX uses the liquid reference hv(T0)-L(T0) and a frozen cp.
    // The remaining liquid includes both retained daughters. Tiny remnants
    // that disappear transfer their liquid enthalpy, not a second latent heat.
    const double m0=old.droplet_mass_kg*old.multiplicity;
    const double m1=remaining-vanished;
    const double hv=x.vapor_absolute_thermochemical_enthalpy_j_per_kg;
    const double latent=x.liquid_properties.latent_heat_j_per_kg;
    const double h0=hv-latent;
    auto& exchange=transfer.back();
    exchange.gas[0]-=dm/dt;
    exchange.gas[1]-=dh/dt;
    exchange.loss[0]+=(m0-m1)/dt;
    exchange.loss[1]+=(m0*h0-m1*h_liquid)/dt;
    if (local.liquid.active() && m1>0.)
      local.liquid.values[CoastLiquidBudget::rebase]+=m1*(local.liquid.reference(p[5])-h_liquid);
    local.vapor_w-=dm*hv/dt;
    local.latent_w-=dm*latent/dt;
    local.sensible_w+=m1*(h_liquid-h0)/dt;
    for (int j=0;j<3;++j) {
      const double u=old.velocity_m_per_s[j];
      const double impulse=m0*(p[j]-u)/dt;
      const double carried=-p[j]*dm/dt;
      local.vapor_n[j]+=carried;
      local.drag_n[j]-=drag[j];
      local.fluctuation_n[j]+=drag[j]-impulse;
      exchange.gas[2+j]+=carried-impulse;
      exchange.loss[2+j]+=(m0*u-m1*p[j])/dt;
      exchange.kinetic+=.5*(m0*u*u-m1*double(p[j])*p[j])/dt;
      // Same velocity midpoint as the kinetic-energy difference,
      // including all vapor that leaves at the updated velocity.
      if(local.liquid.active()) {
        const double mid=.5*(u+p[j]);
        auto& terms=local.liquid.values;
        terms[CoastLiquidBudget::carried]+=.5*carried*p[j];
        terms[CoastLiquidBudget::drag]-=drag[j]*mid;
        terms[CoastLiquidBudget::fluctuation]+=(drag[j]-impulse)*mid;
      }
    }
    if (retain) keep(d);
  }
  local.active=int(next.part.size())-local.parked;
  local.daughters=int(next.daughters.size());
  for (const auto& r:next.daughters) {
    const double kg=volume(r[6]*1.e-6)*liquid_density(r[8])*r[7];
    local.final_kg+=kg;
    local.liquid.observe(CoastLiquidBudget::final,kg,r.data()+3);
  }
}

// Keep evaluation with the film so the species order and reference
// cannot drift between the budget and the actual interphase update.
double liquid_reference(const PdfSpecies& vapor,double molar_mass,double pressure,double t) {
  const auto phase=spray::detail::evaluate_kerosene_phase(t,pressure,t);
  if(!phase.available) throw std::runtime_error("unavailable liquid reference");
  return enthalpy(vapor,t)/molar_mass-phase.latent_heat_j_per_kg;
}
}  // namespace hundun::detail::coast_drops

namespace hundun::detail {
double CoastLiquidBudget::reference(double temperature) const {
  return coast_drops::liquid_reference(vapor,molar_mass,pressure_pa,temperature);
}

void CoastLiquidBudget::observe(Sample which,double kg,const float* p) {
  if(!active() || kg==0.) return;
  auto* row=values.data()+width*which;
  row[0]+=kg;
  row[1]+=kg*reference(p[5]);
  row[3]+=kg*pressure_pa/coast_drops::liquid_density(p[5]);
  for(int i=0;i<3;++i) {
    row[2]+=.5*kg*p[i]*p[i];
    row[4+i]+=kg*p[i];
  }
}
}  // namespace hundun::detail
#endif
