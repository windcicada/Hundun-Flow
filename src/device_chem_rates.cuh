// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_chem_detail.hpp"

namespace hundun::detail::device::material {

struct Rates {
  double density, forward[5], reverse; // g/cm^3, kinetic cgs units

  __device__ static double potential(const Kinetic& s,double t,const double* basis) {
    const double* a=t>s.split ? s.high : s.low;
    double sum=0.;
    for(int i=0;i<5;++i) sum+=basis[i]*a[i];
    return sum+a[6]-a[5]/t;
  }

  __device__ void prepare(const Model& m,double t,double rho) {
    density=rho*1.e-3;
    const double logarithm=log(t), square=t*t;
    for(int j=0;j<5;++j) {
      const auto& r=m.reaction[j];
      forward[j]=r.a*exp(r.exponent*logarithm-r.activation/t);
    }
    const double b[]={logarithm-1.,t/2.,square/6.,square*t/12.,square*square/20.};
    const double equilibrium=-potential(m.kinetic[3],t,b)-potential(m.kinetic[4],t,b)
                            +potential(m.kinetic[2],t,b)+potential(m.kinetic[5],t,b);
    reverse=forward[4]/fmax(1.e-300,exp(fmin(equilibrium,log(1.e300))));
  }

  // Extend fractional orders through zero for the signed Newton iterates.
  __device__ static double continued(double x,double order) {
    constexpr double edge=1.e-14;
    return x>=edge ? pow(x,order) :
      x*pow(edge,order-1.)*(2.-order+(order-1.)*fmax(0.,x)/edge);
  }

  __device__ void evaluate(const Model& m,const double* y,double* f) const {
    double c[6];
    for(int i=0;i<6;++i) {
      const double mass=y[i]*m.weight[i];
      c[i]=density*((i==0 || i==5) ? mass : fmax(mass,0.))/m.kinetic[i].weight;
    }
    const double burn=forward[0]*continued(c[0],.5)*pow(c[1],1.25);
    const double steam=forward[1]*c[0]*c[4];
    const double water=forward[2]*continued(c[5],.25)*pow(c[1],1.5);
    const double split=forward[3]*c[4]*c[1]*pow(fmax(c[5],1.e-12),-.75);
    const double shift=forward[4]*c[3]*c[4]-reverse*c[2]*c[5];
    // Keep the separate reactant and product terms of the dissociation.
    f[0]=(0.-steam-burn)/density;
    f[1]=(0.-.5*burn-.5*water-split+1.5*split)/density;
    f[2]=(0.+shift)/density;
    f[3]=(0.-shift+steam+burn)/density;
    f[4]=(0.-steam-shift+water-split)/density;
    f[5]=(0.+3.*steam+shift+2.*burn-water-split+2.*split)/density;
    f[6]=0.;
  }
};

}  // namespace hundun::detail::device::material
