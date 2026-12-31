// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "portable.hpp"
#include "chem_activation.hpp"
#include <mpi.h>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace hundun::detail {

// SI units: K, kg/m³, J/kg, J/(kg K), Pa s and W/(m K). The transport
// entries are zero unless explicitly requested. All Y arrays are in phase
// order and include the caller's closed remainder species.
struct GasPoint {
  double t{},rho{},h{},cp{},mu{},k{};
};

// One exclusive set of thermochemical workspaces per MPI rank. Neither
// the cached rate library nor its reaction state is a flow checkpoint.
class GasPhase {
 public:
  // Absolute resolution of the per-species integrator state in kmol/kg.
  static constexpr double molar_tolerance=1.e-10;
  GasPhase();
  ~GasPhase();
  GasPhase(GasPhase&&) noexcept;
  GasPhase& operator=(GasPhase&&) noexcept;
  GasPhase(const GasPhase&)=delete;
  GasPhase& operator=(const GasPhase&)=delete;

  // Collective for generated rates. The caller agrees on the mode first.
  void open(MPI_Comm comm,const std::filesystem::path& root,const std::string& file,
            const std::string& sha256,const std::string& phase,
            const std::string& closure,const std::string& rates,
            const std::string& thermo,unsigned fields=0);
  const portable::GasIdentity& identity() const;
  const std::vector<double>& formation() const;  // J/kg at 298.15 K
  std::size_t closure() const;
  std::uint64_t fingerprint() const;

  bool pt(double p,double t,const double* y,GasPoint& out,bool transport=false) noexcept;
  bool ph(double p,double h,const double* y,GasPoint& out,bool transport=false) noexcept;
  bool viscosity(double p,double t,const double* y,double& mu) noexcept;
  // Positive heat denotes energy released per unit volume during dt [J/m³].
  // A supplied range applies to the actual PH entrance. Zero steps on
  // success means the inactive state and zero increments were returned.
  bool react(double p,double h,const double* y,double dt,double* result,
             GasPoint& out,double& heat,unsigned& steps,const ReactionRange* range=nullptr) noexcept;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace hundun::detail
