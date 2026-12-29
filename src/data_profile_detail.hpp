// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "types.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace hundun::detail {

// Temperature and composition at fixed background pressure and velocity.
// No mesh indices, chemistry backend or restart state enter the profile.
struct InitialProfile {
  Real3 center{},axis{};
  double radius{},width{},temperature{};
  double phi{},stoich_ratio{};  // both zero for a mass-fraction blend

  // Distance to the central circle. Radius zero gives a spherical kernel.
  double weight(Real3 point) const noexcept {
    const Real3 r{point.x-center.x,point.y-center.y,point.z-center.z};
    const double h=r.x*axis.x+r.y*axis.y+r.z*axis.z;
    const double radial=std::hypot(r.x-h*axis.x,r.y-h*axis.y,r.z-h*axis.z);
    const double x=h/width,y=(radial-radius)/width;
    const double t=std::max(0.,1.-.25*(x*x+y*y));
    return t*t*t*t;
  }

  // With a varying equivalence ratio, blend pure feed streams with the
  // local fuel mass fraction, not the prepared mixture with weight w.
  double sample(double w,double background_k,const double* base,const double* feed,
                std::size_t count,double* y) const noexcept {
    const double fraction=phi>0.?w*phi/(stoich_ratio+w*phi):w;
    for(std::size_t i=0;i<count;++i) y[i]=(1.-fraction)*base[i]+fraction*feed[i];
    return background_k+w*(temperature-background_k);
  }
};

}  // namespace hundun::detail
