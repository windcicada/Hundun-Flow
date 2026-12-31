// SPDX-License-Identifier: Apache-2.0
#include "flow_block_ark_detail.hpp"
#include "supersonic_recover_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace {
using namespace hundun;
using namespace hundun::detail;
using namespace hundun::detail::block_ark;
using Rate=std::array<double,7>;
constexpr Rate zero{};
constexpr double eps=std::numeric_limits<double>::epsilon();

struct Cell {
  double y[2]{.5,1.};
  GasConserved u{2.,{3.,-4.,5.},-10.,{y,2}};
  Rate values() const {
    const auto v=u.momentum_density;
    return {u.density,v.x,v.y,v.z,u.energy_density,y[0],y[1]};
  }
};

void check(bool ok,const char* name) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",name);
    std::exit(1);
  }
}

bool near(double a,double b) {
  return std::abs(a-b)<=16.*eps*std::max({1.,std::abs(a),std::abs(b)});
}

void stages() {
  Cell from,base,last,out;
  const auto start=from.values();
  const Rate slope{.5,1.,-2.,3.,4.,.25,.125};
  Rate mid{};
  for(std::size_t k=0;k<mid.size();++k) mid[k]=2.*ark::gamma_ark*slope[k];
  check(known(0,1.,from.u,nullptr,nullptr,nullptr,nullptr,base.u) &&
        base.values()==start,"stage zero");
  check(known(1,1.,from.u,slope.data(),zero.data(),nullptr,nullptr,base.u),"first base");
  check(known(2,1.,from.u,zero.data(),zero.data(),mid.data(),zero.data(),last.u),
        "implicit base");
  check(accept(1.,from.u,zero.data(),mid.data(),slope.data(),out.u),"weighted");
  for(std::size_t k=0;k<mid.size();++k) {
    check(near(base.values()[k],start[k]+ark::gamma_ark*slope[k]),"first coefficient");
    check(near(out.values()[k],last.values()[k]+ark::gamma_ark*slope[k]),"zero remainder");
    check(near(out.values()[k],start[k]+.5*slope[k]),"linear in time");
  }

  // R(t)=S(t)=t*slope: no last implicit increment, but the last stage and
  // the accepted state differ by (2*gamma*alpha-1/2)*slope.
  check(known(2,1.,from.u,zero.data(),zero.data(),mid.data(),mid.data(),last.u),"explicit base");
  const double factor=2.*ark::gamma_ark*ark::alpha;
  for(std::size_t k=0;k<mid.size();++k)
    check(near(last.values()[k],start[k]+factor*slope[k]),"last stage");
  check(near(difference(last.u,out.u,1.,100.),(factor-.5)*std::sqrt(14.)/last.u.density),
        "scaled momentum");
  check(out.u.energy_density<0. && from.values()==start,"formation energy and immutable start");
}

void traces() {
  constexpr double tiny=1.e-30;
  Cell from,base,out,peer,other;
  from.y[0]=0.;
  peer.y[0]=2.*tiny;
  Rate f{},s{},end{};
  s[5]=-tiny;
  end[5]=3.*tiny;
  check(known(2,1.,from.u,zero.data(),zero.data(),zero.data(),s.data(),base.u) &&
        base.y[0]<0. && base.y[0]+ark::gamma_ark*end[5]>0.,"signed base");
  // A positive last stage can still give a negative weighted trace.
  f[5]=tiny;
  end[5]=-1.5*tiny;
  check(known(2,1.,from.u,f.data(),zero.data(),zero.data(),zero.data(),base.u) &&
        base.y[0]-ark::gamma_ark*tiny>0.,"positive last stage");
  check(!accept(1.,from.u,f.data(),zero.data(),end.data(),out.u) &&
        out.y[0]<0. && !from.y[0],"negative independent trace");
  // A replay with the same donor rate on both sides of the face. Here
  // only the third rate differs; in production all stages must be rebuilt.
  end[5]=-tiny;
  check(accept(1.,from.u,f.data(),zero.data(),end.data(),out.u),"replayed");
  check(accept(1.,peer.u,end.data(),zero.data(),f.data(),other.u),"other side");
  check(out.y[0]>0. && std::abs((out.y[0]+other.y[0])/tiny-2.)<=4.*eps,"paired inventory");
}

void composition() {
  Cell from,out;
  out.y[0]+=.125;
  out.y[1]+=.125;
  check(difference(from.u,out.u,300.,1.e5)==.125,"balance species change");
  from.u.density=1.;
  from.y[0]=1.-eps;
  from.y[1]=2.*eps;
  double copy[]{from.y[0],from.y[1]};
  check(point::close_remainder({copy,2}) &&
        accept(1.,from.u,zero.data(),zero.data(),zero.data(),out.u) &&
        out.values()==from.values(),"closure roundoff without editing the state");
  from.y[1]=8.*eps;
  check(!admissible(from.u),"negative balance species");
  from.y[1]=0.;
  Rate invalid{};
  invalid[6]=std::numeric_limits<double>::infinity();
  check(!known(1,1.,from.u,invalid.data(),zero.data(),nullptr,nullptr,out.u),"nonfinite rate");
  check(!accept(1.,from.u,zero.data(),zero.data(),zero.data(),from.u),"aliased output");
  GasConserved single{1.,{},-3.,{}},result{};
  check(accept(1.,single,zero.data(),zero.data(),zero.data(),result) &&
        difference(single,result,300.,1.e5)==0.,"no independent species");
}
}  // namespace

int main() {
  stages();
  traces();
  composition();
  return 0;
}
