// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_link_detail.hpp"

#ifdef HUNDUN_COAST_RUNTIME
#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <stdexcept>

namespace hundun::detail {
namespace {
// These are the REAL constants widened by the original thermal data reader.
// Kinetics has its own mass table and standard pressure.
constexpr double gas_constant=8314.3f;
constexpr double lower=273.15f,upper=6000.;

double number(std::string field) {
  std::replace(field.begin(),field.end(),'D','E');
  std::replace(field.begin(),field.end(),'d','e');
  return std::stod(field);
}

template<class Curve>
double enthalpy(const Curve& c,double t) {
  return c[5]+t*(c[0]+t*(c[1]*.5+t*(c[2]/3.+t*(c[3]*.25+t*c[4]*.2))));
}
template<class Curve>
double capacity(const Curve& c,double t) {
  return c[0]+t*(c[1]+t*(c[2]+t*(c[3]+t*c[4])));
}
} // namespace

void LinkGas::read_thermal(const Path& dir) {
  const std::map<std::string,double> mass{
      {"H",1.00797f},{"C",12.0112f},{"O",15.9994f},{"N",14.0067f},
      {"AR",39.948f},{"HE",4.002602f}};
  const auto& names=id_.species_names;
  const auto& elements=id_.element_names;
  const auto ns=names.size(),ne=elements.size();
  thermal_.resize(ns);
  id_.element_counts.assign(ne*ns,0);
  auto& w=id_.molecular_weights_kg_per_kmol;
  w.assign(ns,0.);
  std::ifstream table(dir/"therm.d");
  for (std::string header;std::getline(table,header);) {
    auto pos=std::find(names.begin(),names.end(),header.substr(0,header.find(' ')));
    if (pos==names.end()) continue;
    const auto k=std::size_t(pos-names.begin());
    if (w[k]>0.) continue; // first table per name, in file order
    if (header.size()<73 || (header[44]!='G' && header[44]!='g'))
      throw std::runtime_error("invalid gas polynomial of "+names[k]);
    for (int j=24;j<44;j+=5) {
      auto name=header.substr(j,2);
      name.erase(std::remove(name.begin(),name.end(),' '),name.end());
      if (name.empty()) continue;
      auto it=std::find(elements.begin(),elements.end(),name);
      const auto atoms=number(header.substr(j+2,3));
      if (it==elements.end() || atoms<0 || atoms!=std::floor(atoms))
        throw std::runtime_error("invalid element in gas table of "+names[k]);
      id_.element_counts[k*ne+(it-elements.begin())]=static_cast<unsigned>(atoms);
      w[k]+=atoms*mass.at(name);
    }
    auto& sp=thermal_[k];
    sp.mid=number(header.substr(65,8));
    std::string line;
    for (int j=0;j<14;++j) {
      if (j%5==0 && !std::getline(table,line)) throw std::runtime_error("truncated therm.d");
      (j<7 ? sp.high : sp.low)[j%7]=number(line.substr(15*(j%5),15));
    }
  }
  for (std::size_t k=0;k<ns;++k) {
    if (!(w[k]>0. && thermal_[k].mid>lower && thermal_[k].mid<upper))
      throw std::runtime_error("absent gas data for "+names[k]);
  }
}

double LinkGas::molar_h(int k,double t) const {
  return gas_constant*enthalpy(thermal_[k].at(t),t);
}

bool LinkGas::pt(double p,double t,const double* y,GasPoint& state) const {
  if (!(p>0. && t>=lower && t<=upper)) return false;
  const auto& wm=id_.molecular_weights_kg_per_kmol;
  double n=0.,h=0.,cp=0.;
  for (std::size_t k=0;k<wm.size();++k) {
    if (y[k]==0.) continue;
    const auto& poly=thermal_[k].at(t);
    const double q=y[k]/wm[k];
    n+=q;
    h+=q*enthalpy(poly,t);
    cp+=q*capacity(poly,t);
  }
  if (!(n>0. && cp>0. && std::isfinite(h))) return false;
  state={t,p/(gas_constant*t*n),gas_constant*h,gas_constant*cp};
  return std::isfinite(state.rho) && state.rho>0.;
}

bool LinkGas::ph(double p,double h,const double* y,GasPoint& state) const {
  if (!std::isfinite(h)) return false;
  // Use the composition-weighted polynomials at the current temperature.
  // Bracket a Newton increment that crosses a NASA interval or overshoots.
  double lo=lower,hi=upper;
  double t=std::clamp(300.+h/1500.,lo,hi);
  for (int it=0;it<32;++it) {
    if (!pt(p,t,y,state)) return false;
    const double dt=(h-state.h)/state.cp;
    if (std::abs(dt)<=1.e-5) return true;
    if (dt>0.) lo=t; else hi=t;
    if (hi-lo<1.e-5) return std::abs(dt)<=.01;
    const double next=t+dt;
    t=next<lo || next>hi ? .5*(hi+lo) : next;
  }
  return false;
}

void LinkGas::prepare_transport() {
  // Major-species correlation used by the imported decks. Each pair of
  // mixing-rule constants is invariant across cells and time steps.
  struct Critical {const char* name;double pressure,temperature;};
  const Critical data[]={{"CO",34.5,133.},{"CO2",72.9,304.2},{"H2",12.80,33.3},
    {"N2",33.5,126.2},{"O2",49.7,154.4},{"H2O",218.4,647.15},{"CH4",45.8,190.7},
    {"C3H8",41.92,369.85},{"AR",33.5,126.2},{"C2H4",50.5,9.7}};
  const auto& wm=id_.molecular_weights_kg_per_kmol;
  for (std::size_t k=0;k<wm.size();++k) {
    for (auto c:data) {
      if (c.name!=id_.species_names[k]) continue;
      const double scale=1.e-7*std::sqrt(wm[k])*std::pow(c.pressure,2./3.)/
          std::pow(c.temperature,1./6.);
      major_.push_back({int(k),c.temperature,scale,0.,0.});
    }
  }
  for (const auto& a:major_) for (const auto& b:major_) {
    const double ratio=wm[a.k]/wm[b.k];
    pair_.push_back(1./std::sqrt(8.*(1.+ratio)));
    root_.push_back(std::pow(ratio,-.25));
  }
}

bool LinkGas::viscosity(double t,const double* y,double& out) {
  if (!(t>0.)) return false;
  for (auto& s:major_) {
    const double v=t/s.tc;
    s.x=y[s.k]/id_.molecular_weights_kg_per_kmol[s.k];
    s.mu=s.scale*(4.610*std::pow(v,.618)-2.04*std::exp(-.449*v)+1.94*std::exp(-4.058*v)+.1);
    if (!(s.mu>0.)) return false;
  }
  out=0.;
  std::size_t index=0;
  for (const auto& a:major_) {
    double denom=0.;
    for (const auto& b:major_) {
      const double phi=1.+std::sqrt(a.mu/b.mu)*root_[index];
      denom+=b.x*pair_[index++]*phi*phi;
    }
    if (!(denom>0.)) return false;
    out+=a.x*a.mu/denom;
  }
  return out>0. && std::isfinite(out);
}

} // namespace hundun::detail
#endif
