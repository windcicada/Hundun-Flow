// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace hundun {

// Exterior face integrals, positive into the domain. Columns have the
// conservative ordering mass [kg/s], momentum [N], energy [W], independent
// species [kg/s]. The last species is the mass remainder. All stages and
// MPI ranks use the same six background slots followed by the patch list.
struct PortExchange {
  static constexpr std::size_t first_species=5;
  std::size_t width{};
  std::vector<double> rates;

  void resize(std::size_t ports,std::size_t independent) {
    if(independent>rates.max_size()-first_species ||
       ports>rates.max_size()/(first_species+independent))
      throw std::length_error("port exchange dimensions");
    width=first_species+independent;
    rates.resize(ports*width);
  }
  void clear() noexcept {
    std::fill(rates.begin(),rates.end(),0.);
  }
  double* row(std::size_t port) noexcept {
    return rates.data()+width*port;
  }
  void integrate(const PortExchange& stage,double weight) noexcept {
    for(std::size_t i=0;i<rates.size();++i) rates[i]+=weight*stage.rates[i];
  }
};

} // namespace hundun
