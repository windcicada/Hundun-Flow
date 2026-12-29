// SPDX-License-Identifier: Apache-2.0
#include "mesh_crossing_detail.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using hundun::Real3;
using namespace hundun::detail::metric;

void require(bool ok,const char* message) {
  if (!ok) throw std::runtime_error(message);
}

template<class F> Block cell(F map) {
  Block b({1,1,1});
  for (int k=0;k<2;++k) for (int j=0;j<2;++j) for (int i=0;i<2;++i)
    b.node[b.index(i,j,k)]=map(double(i),double(j),double(k));
  return b;
}

void check(const CellExit& e,int side,unsigned sides,double fraction,Real3 point,Real3 normal) {
  require(e.valid && e.hit,"missed exit");
  require(e.side==side && e.sides==sides,"wrong side or tie");
  require(std::abs(e.fraction-fraction)<3.e-12,"crossing time");
  const auto dx=difference(e.point,point);
  require(dot(dx,dx)<1.e-26,"contact point");
  const auto size=std::sqrt(dot(normal,normal));
  const auto dn=difference(e.normal,{normal.x/size,normal.y/size,normal.z/size});
  require(dot(dn,dn)<1.e-22,"outward unit normal");
}

void stays(const CellExit& e) {
  require(e.valid && !e.hit && e.side==-1 && e.sides==0,"spurious crossing");
}

void affine() {
  auto cube=cell([](double i,double j,double k){return Real3{i,j,k};});
  const int p=cube.index(1,1,1);
  const Real3 c{.5,.5,.5},edge{1.,1.,.5};
  stays(first_exit(cube,p,c,c));
  stays(first_exit(cube,p,edge,c));
  stays(first_exit(cube,p,edge,{1.,.3,.6}));
  check(first_exit(cube,p,c,{1.5,1.5,.5}),1,2|8,.5,edge,{1.,0.,0.});
  check(first_exit(cube,p,edge,{1.5,1.5,.5}),1,2|8,0.,edge,{1.,0.,0.});
  check(first_exit(cube,p,c,{}),0,1|4|16,1.,{},{-1.,0.,0.});
  check(first_exit(cube,p,{1.,.25,.5},{1.,1.25,.5}),3,8,.75,edge,{0.,1.,0.});
  check(first_exit(cube,p,c,{2.,2.5,.5}),3,8,.25,{.875,1.,.5},{0.,1.,0.});
  require(!first_exit(cube,p,{2.,.5,.5},c).valid,"foreign start");

  auto map=[](double u,double v,double w) {
    return Real3{.105+.0005*(u+.5*v),.21+.0005*v,.0005*(w+.2*v)};
  };
  auto skew=cell(map);
  check(first_exit(skew,p,map(.2,.4,.8),map(1.4,.4,.8)),1,2,2./3.,
        map(1.,.4,.8),{1.,-.5,0.});
  check(first_exit(skew,p,map(1.,.4,.8),map(1.1,.4,.8)),1,2,0.,
        map(1.,.4,.8),{1.,-.5,0.});
}

void saddle() {
  auto height=[](double x,double y){return 1.+(x-.5)*(y-.5);};
  auto a=cell([&](double x,double y,double k){return Real3{x,y,k*height(x,y)};});
  auto b=cell([&](double i,double x,double y){return Real3{x,y,height(x,y)+i};});
  const int p=a.index(1,1,1);
  auto at=[](double x){return Real3{x,x,1.0625};};
  // Both endpoints lie in a. The segment exits a, then re-enters it.
  check(first_exit(a,p,at(.125),at(.875)),5,32,1./6.,at(.25),{.25,.25,1.});
  check(first_exit(a,p,at(.875),at(.125)),5,32,1./6.,at(.75),{-.25,-.25,1.});
  check(first_exit(a,p,at(.125),at(.25)),5,32,1.,at(.25),{.25,.25,1.});
  check(first_exit(a,p,at(.25),at(.875)),5,32,0.,at(.25),{.25,.25,1.});
  stays(first_exit(a,p,at(.25),at(.125)));
  stays(first_exit(a,p,{.125,.125,1.},{.875,.875,1.}));
  check(first_exit(b,p,at(.5),at(.125)),0,1,2./3.,at(.25),{-.25,-.25,-1.});
  // Enter b on -i at t=0, leave through that same side at t=.8.
  check(first_exit(b,p,at(.25),at(.875)),0,1,.8,at(.75),{.25,.25,-1.});
}

}  // namespace

int main() {
  affine();
  saddle();
  std::cout<<"first exit: affine, face starts, ties, saddle pair and tangency passed\n";
}
