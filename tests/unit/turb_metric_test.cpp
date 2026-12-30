// SPDX-License-Identifier: Apache-2.0
#include "turb_metric_detail.hpp"
#include "supersonic_transport_detail.hpp"
#include "turb_model_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

namespace {
using namespace hundun;
using Directions=std::array<Real3,3>;

bool near(double x,double y) {
  return std::abs(x-y)<=128.*std::numeric_limits<double>::epsilon()*
         std::max(std::abs(x),std::abs(y));
}

// Proper rotation about an oblique axis, mixing all three derivative columns.
constexpr double r[3][3]={{1./3.,2./3.,2./3.},{2./3.,1./3.,-2./3.},{-2./3.,2./3.,-1./3.}};

bool rotated(const VelocityGradient& g,Directions d,double c,double expected) {
  for (auto& x:d) {
    auto row=[&](int i) { return r[i][0]*x.x+r[i][1]*x.y+r[i][2]*x.z; };
    x={row(0),row(1),row(2)};
  }
  VelocityGradient rotated{};
  for (int i=0;i<3;++i) for (int j=0;j<3;++j)
    for (int a=0;a<3;++a) for (int b=0;b<3;++b)
      rotated.value[3*i+j]+=r[i][a]*g.value[3*a+b]*r[j][b];
  double nu{};
  return detail::metric::vreman(rotated,d,c,nu) && near(nu,expected);
}

bool channel(const VelocityGradient& g,const TurbulencePlanSpec& spec,double c,double slope) {
  const Directions d{{{1.,slope,0.},{0.,1.,0.},{0.,0.,1.}}};
  const double b=25.+16.*slope+20.*slope*slope;
  const double expected=c*std::sqrt(b/10.);
  double nu{};
  if (!detail::metric::vreman(g,d,c,nu) || !near(nu,expected) ||
      !rotated(g,d,c,expected)) return false;

  // Compare to the existing mapped channel's principal axes and density conversion.
  GasGrid grid;
  grid.cells={1,1,1};
  grid.spacing={1.,1.,1.};
  const GasColumn column{1.,1.,slope,slope};
  const double eta[]{0.,1.};
  grid.columns={&column,1};
  grid.eta={eta,2};
  GasFace cell{};
  cell.density=1.75;
  detail::GasTransport tr;
  tr.turbulence=spec;
  tr.gradient={g.value};
  tr.eddy.resize(1);
  if (!tr.subgrid(grid,&cell)) return false;
  std::printf("s=%+.0f B=%.0f nu=%.15g delta_principal=%.3g\n",slope,b,nu,
              nu-tr.eddy[0]/cell.density);
  return near(cell.density*nu,tr.eddy[0]);
}
}  // namespace

int main() {
  using namespace hundun;
  const VelocityGradient g{{1.,2.,0.,0.,1.,0.,0.,0.,-2.}};
  TurbulencePlanSpec spec{TurbulenceKind::vreman};
  const auto* model=detail::turbulence_model(spec.kind);
  if (!model) return 1;
  const double c=model->coefficient(spec);
  for (double slope:{0.,1.,-1.}) if (!channel(g,spec,c,slope)) return 2;

  spec.vreman_coefficient=.031;
  const double factor=model->coefficient(spec);
  const Real3 h{.002,.0003,.0008};
  const Directions d{{{h.x,0.,0.},{0.,h.y,0.},{0.,0.,h.z}}};
  double nu{},ref{};
  if (!vreman_kinematic_viscosity(g,h,factor,ref) ||
      !detail::metric::vreman(g,d,factor,nu) || !near(nu,ref) ||
      !rotated(g,d,factor,ref)) return 3;

  // A rank-one shear remains rank one on a skew 3-D cell.
  const Directions skew{{{1.,1.,.5},{.5,2.,.25},{0.,.5,3.}}};
  const VelocityGradient shear{{0.,2.,0.,0.,0.,0.,0.,-1.,0.}};
  if (!detail::metric::vreman(shear,skew,c,nu) || nu!=0.) return 4;
  std::puts("Cartesian, mapped channel, simultaneous rotation and rank-one shear passed");
}
