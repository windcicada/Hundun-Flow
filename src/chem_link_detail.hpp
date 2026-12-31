// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_phase_detail.hpp"
#include <array>
#include <utility>

namespace hundun::detail {

// A linked mechanism and one rank-local workspace. All public operations
// take SI pressure and density. Rates use specific moles, kmol/(kg s).
// Gas enthalpy includes formation, using the thermal table of the archive.
class LinkGas {
 public:
  LinkGas()=default;
  LinkGas(const LinkGas&)=delete;
  LinkGas& operator=(const LinkGas&)=delete;
  ~LinkGas();

  void open(const std::filesystem::path& directory, const std::string& name,
            const std::filesystem::path& library={},const std::string& sha={});
  const portable::GasIdentity& identity() const {return id_;}
  int index(const std::string& name) const;
  std::size_t closure() const {return inert_;}
  std::size_t reactions() const {return rows_.size();}
  bool reduced() const {return provider_!=nullptr;}
  double molar_h(int k,double t) const;
  bool pt(double p,double t,const double* y,GasPoint& state) const;
  bool ph(double p,double h,const double* y,GasPoint& state) const;
  bool viscosity(double t,const double* y,double& out);
  bool observe(const GasPoint& state,double p,const double* q,double* dq);
  bool react(double p,const GasPoint& initial,const double* y,double dt,double* final,
             double& heat,unsigned& steps);
  double peak_negative() const {return negative_;}
  double peak_mass() const {return mass_;}
  double peak_element() const {return element_;}

 private:
  using Path=std::filesystem::path;
  using Curve=std::array<double,7>;
  struct Species {
    double mid{};
    Curve low{},high{};
    const Curve& at(double t) const {return t>mid ? high : low;}
  };
  struct Rate {double a{},b{},e{};};
  struct Reaction {
    Rate fwd,rev,low;
    int nf{},nr{},degree{},body{-1},fall{};
    bool reversible{},explicit_reverse{};
    std::array<int,4> left{},right{};
    std::array<double,4> broad{};
    double f{},r{},ratio{},log_center{};
  };
  using Body=std::vector<std::pair<int,double>>;
  struct Transport {int k;double tc,scale,mu,x;};
  portable::GasIdentity id_;
  std::size_t inert_{};
  std::vector<Species> thermal_,equilibrium_;
  std::vector<Reaction> rows_;
  std::vector<Body> bodies_;
  std::vector<Transport> major_;
  std::vector<double> pair_,root_,formation_,c_,potential_,mix_,ratio_;
  std::vector<double> trial_,start_,tolerance_,work_,element_sum_;
  std::vector<int> iw_;
  double rho_{},p_{},t_{},mass_{},negative_{},element_{};
  bool failed_{};
  // Optional, explicitly supplied reduced mechanism, independent of the
  // integrator. Arguments are n, T, rho, p, q, dq/dt, prepare flag.
  using Rates=int(*)(int,double,double,double,const double*,double*,int);
  void* library_{};
  Rates provider_{};

  void read_link(const Path& directory);
  void read_thermal(const Path& directory);
  void prepare_transport();
  bool prepare(double t,double rho,double p,const double* q,double* scratch);
  bool rates(const double* q,double* dq);
  static void rhs(int*,double*,double*,double*,double*,int*) noexcept;
  static thread_local LinkGas* active_;
};

} // namespace hundun::detail
