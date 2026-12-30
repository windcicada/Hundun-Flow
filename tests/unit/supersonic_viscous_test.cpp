// SPDX-License-Identifier: Apache-2.0
#include "supersonic_viscous_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;
using detail::GasTransport;
constexpr double weights[]{8.,20.,32.};
constexpr double yl[]{.2,.35},yr[]{.29,.30};
constexpr double inv_sc[]{1.5,1.1,.75};
constexpr double diffusion[]{.013,.009,.018};
constexpr Real3 gy[]{{.1,-.1,.1},{.03,.08,-.08}};
constexpr std::array<Real3,3> gradient{{{2.,-1.,3.},{4.,-2.,1.},{-3.,2.,5.}}};
constexpr GasFace left{1.,110000.,700.,{3.,-1.,2.},0.,0.,0.,{yl,2}};
constexpr GasFace right{1.,113700.,760.,{5.7,.4,5.6},0.,0.,0.,{yr,2}};

bool close(double x,double y) {
  return std::abs(x-y)<=2.e-12*std::max({1.e-6,std::abs(x),std::abs(y)});
}

void setup(GasTransport& tr) {
  tr.mass_flux.resize(3);
  tr.composition.resize(3);
  tr.inverse_sc.assign(inv_sc,inv_sc+3);
  tr.turbulence.kind=TurbulenceKind::vreman;
  tr.turbulence.turbulent_schmidt=.8;
  tr.turbulence.turbulent_prandtl=.9;
  tr.eddy={.001,.004};
}

// Regression against the actual Cartesian operator on stretched cells.
bool cartesian(const SupersonicGas& gas,GasTransport& tr) {
  const GasFace cells[]{left,right};
  GasGrid grid;
  const Real3 widths[]{{.42,.42,.42},{.98,.98,.98}};
  grid.widths={widths,2};
  tr.gradient.resize(2);
  for (auto& g:tr.gradient) g={2.,-1.,3.,4.,-2.,1.,-3.,2.,5.};
  const ViscousCell a{left,gradient,{},{},{gy,2},{},.001};
  const ViscousCell b{right,gradient,{},{},{gy,2},{},.004};
  const Real3 axes[]{{2.8,0.,0.},{0.,2.8,0.},{0.,0.,2.8}};
  for (unsigned d=0;d<3;++d) {
    double j[2]{},k[2]{};
    GasFlux ref{},f{};
    ref.species={j,2}; f.species={k,2};
    if (!tr.add(gas,grid,cells,0,1,d,0,ref,nullptr)) return false;
    const Face face{axes[d],{},4.,{}};
    if (!add_viscous(gas,face,.3,a,b,tr,f)) return false;
    if (!close(ref.momentum.x,f.momentum.x) || !close(ref.momentum.y,f.momentum.y) ||
        !close(ref.momentum.z,f.momentum.z) || !close(ref.energy,f.energy) ||
        !close(j[0],k[0]) || !close(j[1],k[1])) return false;
  }
  return true;
}

enum class Law { table, common, mixture };

bool inclined(const SupersonicGas& gas,Law law) {
  // d=(.2,.1,.8), S=2.8 n, n=(2,-3,6)/7, w=.3. Use deliberately
  // biased normal velocity slopes to exercise the normal replacement.
  const Face face{{.8,-1.2,2.4},{},4.,{0.,-1.6,-.8}};
  const Face reverse{{-.8,1.2,-2.4},{},4.,{0.,1.6,.8}};
  auto g=gradient;
  g[1]={6.,-5.,7.};
  const auto mw=[](const double* y) {
    return 1./(y[0]/8.+y[1]/20.+(1.-y[0]-y[1])/32.);
  };
  Real3 gx[2]{{.2,.1,0.},{-.03,.07,0.}};
  for (int i=0;i<2;++i)
    gx[i].z=((yr[i]*mw(yr)-yl[i]*mw(yl))/weights[i]-.2*gx[i].x-.1*gx[i].y)/.8;
  // Perturb the two slopes unequally. Their face value must still recover
  // the affine field with right weight .3, even when traces are swapped.
  const Real3 dt{120.,-40.,50.},dp{-1200.,3400.,4500.};
  Real3 ya[]{gy[0],gy[1]},yb[]{gy[0],gy[1]};
  Real3 xa[]{gx[0],gx[1]},xb[]{gx[0],gx[1]};
  ya[1].z+=.03; yb[1].z-=.07;
  xa[0].y+=.03; xb[0].y-=.07;
  ViscousCell a{left,g,dt,dp,{ya,2},{xa,2},.001};
  ViscousCell b{right,g,dt,dp,{yb,2},{xb,2},.004};
  a.velocity[0].z+=.3; b.velocity[0].z-=.7;
  a.pressure.y+=30.; b.pressure.y-=70.;
  a.temperature.z+=3.; b.temperature.z-=7.;
  constexpr double t=718.,p=111110.,mu=.003,mut=.0019,lambda=.07,rho=.9;
  const double y[]{.227,.335,.438};
  GasTransport tr;
  setup(tr);
  if (law!=Law::table) tr.inverse_sc.clear();
  if (law==Law::common) tr.molecular_schmidt=.71;
  auto sample=[&](double pressure,double temp,Span<const double> mix,FaceMaterial& out)->Status {
    if (!close(pressure,p) || !close(temp,t) || mix.size!=2 ||
        !close(mix.data[0],y[0]) || !close(mix.data[1],y[1]))
      return {StatusCode::numerical_failure,1U};
    out.molecular={mu,lambda};
    if (law==Law::mixture) {
      out.density=rho;
      out.weights={weights,3};
      out.diffusivity={diffusion,3};
    }
    return {};
  };
  auto normal=[](Real3 v) {return (2.*v.x-3.*v.y+6.*v.z)/7.;};
  const double dy[]{normal(gy[0]),normal(gy[1]),-normal(gy[0])-normal(gy[1])};
  const double dx[]{normal(gx[0]),normal(gx[1]),-normal(gx[0])-normal(gx[1])};
  double j[3]{},drift{},cp{};
  for (int k=0;k<3;++k) {
    const double r=weights[k]/mw(y);
    if (law==Law::mixture)
      j[k]=-rho*diffusion[k]*(r*dx[k]+y[k]*(1.-r)*normal(dp)/p);
    else j[k]=-mu*(law==Law::common?1./.71:inv_sc[k])*dy[k];
    drift+=j[k];
    cp+=y[k]*3.5*kUniversalGasConstant/weights[k];
  }
  // Use all three species enthalpies, including closure, in the reference.
  double h{};
  for (int k=0;k<3;++k) {
    j[k]-=y[k]*drift+mut*dy[k]/.8;
    h+=3.5*kUniversalGasConstant*t/weights[k]*j[k];
  }
  const double scale=(mu+mut)/21.;
  const Real3 traction{-23.*scale,138.*scale,93.*scale};
  const double work=3.81*traction.x-.58*traction.y+3.08*traction.z;
  const double energy=h-work-(lambda+cp*mut/.9)*normal(dt);
  for (int sign:{1,-1}) {
    double species[]{.002,-.003};
    GasFlux f{.1,{.01,.02,-.03},7.,{species,2},-42.,67.,GasFallback::wave};
    const auto status=sign>0?add_viscous(gas,face,.3,a,b,tr,f,sample):
                             add_viscous(gas,reverse,.7,b,a,tr,f,sample);
    if (!status || f.mass!=.1 || f.left_speed!=-42. || f.right_speed!=67. ||
        f.fallback!=GasFallback::wave) return false;
    if (!close(f.momentum.x,.01-sign*traction.x) || !close(f.momentum.y,.02-sign*traction.y) ||
        !close(f.momentum.z,-.03-sign*traction.z) || !close(f.energy,7.+sign*energy) ||
        !close(species[0],.002+sign*j[0]) || !close(species[1],-.003+sign*j[1])) return false;
    for (int k=0;k<3;++k) if (!close(tr.mass_flux[k],sign*j[k])) return false;
    if (std::abs(tr.mass_flux[0]+tr.mass_flux[1]+tr.mass_flux[2])>1.e-17) return false;
  }
  return true;
}
}  // namespace

int main() {
  using namespace hundun;
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(3,test::test_air());
  for (int i=0;i<3;++i) {
    spec.species[i].stable_name=std::string(1,char('a'+i));
    spec.species[i].molecular_weight=weights[i];
  }
  const TransportedScalarSpec order[]{{"a",TransportedScalarRole::species},
                                      {"b",TransportedScalarRole::species}};
  SupersonicGas gas;
  GasTransport tr;
  setup(tr);
  if (!SupersonicGas::compile(spec,{order,2},gas) ||
      !TransportPlan::compile(spec,gas.thermo(),tr.material)) return 1;
  if (!cartesian(gas,tr)) return 2;
  if (!inclined(gas,Law::table)) return 3;
  if (!inclined(gas,Law::common)) return 4;
  if (!inclined(gas,Law::mixture)) return 5;
  std::puts("metric viscous flux: Cartesian, affine stress, heat, species and reversal passed");
}
