// SPDX-License-Identifier: Apache-2.0
#include "../../src/discrete_cartesian_detail.hpp"
#include <iostream>
#include <iomanip>
int main() {
  double rho,volume,dt;std::array<double,6> flux;
  while(std::cin>>rho>>volume>>dt) {
    for(auto& f:flux)std::cin>>f;
    hundun::detail::CellConvectiveCflResult result;
    if(hundun::detail::evaluate_cell_convective_cfl(rho,volume,flux,{{1,1,1,1,1,1}},dt,result)
        !=hundun::detail::CellConvectiveCflStatus::success)return 1;
    std::cout<<std::setprecision(17)<<result.directional_max<<' '<<result.out<<' '<<result.absolute<<'\n';
  }
}
