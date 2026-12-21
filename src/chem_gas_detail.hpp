// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <mpi.h>
#include <cstddef>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace hundun::chemistry { struct MaterialRates; }

namespace hundun::detail {

struct GasState {
  double t{},p{};
  std::vector<double> y;
};

struct GasWork {
  long long steps{},calls{},jacobians{},retries{};
};

struct GasKernel {
  using Rate = int(*)(double,double,const double*,double*,double*,double*);
  std::shared_ptr<void> library;
  Rate rate{};
  std::vector<std::string> names;
  std::vector<double> weights;
  double gas_constant{},t_min{},t_max{};
  std::vector<std::size_t> to_phase,from_phase;
  // Per-reactor scratch. Do not share a single instance between threads.
  mutable std::vector<double> scratch;
  void load(const std::string& path,const std::string& sha,const std::string& key,bool standalone=true);
  void evaluate(double t,double p,const std::vector<double>& y,
                std::vector<double>& wdot,std::vector<double>& cp,std::vector<double>& h) const;
};

GasWork advance_gas(const GasKernel& gas,GasState& state,double dt);
int run_gas(MPI_Comm comm,int argc,char** argv);

// The caller agrees on the selected backend before this collective.
std::shared_ptr<const chemistry::MaterialRates> load_rates(
    MPI_Comm comm,const std::filesystem::path& root,const std::filesystem::path& mechanism,
    const std::string& phase,const std::string& sha,
    const std::string& backend="generated",const std::string& thermal="source_nasa7");
}  // namespace hundun::detail
