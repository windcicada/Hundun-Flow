// SPDX-License-Identifier: Apache-2.0
#include "mesh_locate_detail.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using hundun::Real3;
using namespace hundun::detail::metric;

void require(bool ok,const char* message) {
  if (!ok) throw std::runtime_error(message);
}

template<class F> void fill(Block& b,int p,F map) {
  for (int k=0;k<2;++k) for (int j=0;j<2;++j) for (int i=0;i<2;++i)
    b.node[p-b.index(1-i,1-j,1-k)]=map(double(i),double(j),double(k));
}

void check(const Block& b,int p,Real3 point,Real3 exact,double scale,
           PointClass expected,unsigned sides=0) {
  const auto r=locate_point(b,p,point);
  require(r.kind==expected && r.sides==sides,"cell or side classification");
  const auto e=difference(r.natural,exact);
  require(std::sqrt(dot(e,e))<3.e-12,"natural coordinates");
  require(r.residual_m>=0. && r.residual_m<2.e-13*scale,"back substitution");
}

void affine() {
  Block b({3,4,2});
  const int p=b.index(2,3,2);
  for (const double h:{1.e-12,4.e-4,1000.}) {
    auto map=[=](double u,double v,double w) {
      return Real3{h*(240.+u+.2*v),h*(-510.+2.*v-.25*w),h*(3.+.2*u+.6*w)};
    };
    fill(b,p,map);
    check(b,p,map(.1,.42,.93),{.1,.42,.93},h,PointClass::inside);
    check(b,p,map(.999999999,.2,.4),{.999999999,.2,.4},h,PointClass::inside);
    check(b,p,map(1.000000001,.2,.4),{1.000000001,.2,.4},h,PointClass::outside);
    check(b,p,map(0.,.2,1.),{0.,.2,1.},h,PointClass::boundary,1u|32u);
    check(b,p,map(1.,0.,0.),{1.,0.,0.},h,PointClass::boundary,2u|4u|16u);
  }
}

// Independently prescribed map with a warped shared face. The second
// block swaps i,j and reverses one axis. Neither block sees the other's grid.
void warped() {
  auto map=[](double u,double v,double w) {
    return Real3{u+.2*v*w+.15*u*v+.05*w,v-.17*u*w+.12*u+.07*v*w,
                 w+.21*u*v-.08*v+.08*u*v*w};
  };
  Block a({1,1,1}),b({2,2,3});
  const int p=a.index(1,1,1),q=b.index(2,1,3);
  fill(a,p,map);
  fill(b,q,[&](double i,double j,double k){return map(1.+j,1.-i,k);});
  check(a,p,map(.97,.92,.89),{.97,.92,.89},1.,PointClass::inside);
  check(a,p,map(.34,.55,-.03),{.34,.55,-.03},1.,PointClass::outside);
  const auto x=map(1.,.38,.74);
  check(a,p,x,{1.,.38,.74},1.,PointClass::boundary,2);
  check(b,q,x,{.62,0.,.74},1.,PointClass::boundary,4);
  check(a,p,map(1.-1.e-8,.38,.74),{1.-1.e-8,.38,.74},1.,PointClass::inside);
  check(b,q,map(1.-1.e-8,.38,.74),{.62,-1.e-8,.74},1.,PointClass::outside);
}

void rejected() {
  Block b({1,1,1});
  const int p=b.index(1,1,1);
  auto fails=[&](Real3 x) {return locate_point(b,p,x).kind==PointClass::invalid;};
  require(fails({}),"collapsed");
  fill(b,p,[](double u,double v,double w){return Real3{v,u,w};});
  require(fails({.5,.5,.5}),"inverted");
  fill(b,p,[](double u,double v,double w){return Real3{u,v,w};});
  const auto nan=std::numeric_limits<double>::quiet_NaN();
  require(fails({0.,nan,0.}),"nonfinite position");
  b.node[p]={.2,.2,.2};
  require(fails({.1,.1,.1}),"fold at far corner");
  b.node[p]={1.,1.,nan};
  require(fails({.1,.1,.1}),"nonfinite vertex");
}
}  // namespace

int main() {
  affine();
  warped();
  rejected();
  std::cout<<"cell inverse: affine, three scales, warped joint, invalid geometry passed\n";
}
