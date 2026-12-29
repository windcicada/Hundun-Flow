// SPDX-License-Identifier: Apache-2.0
#include "mesh_metric_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace {
using hundun::Real3;
using hundun::detail::metric::Face;
using hundun::detail::metric::build_face;
using hundun::detail::metric::gradient_flux;
using Quad = std::array<Real3, 4>;

bool near(double a, double b) {
  return std::abs(a-b) <= 32.*std::numeric_limits<double>::epsilon() *
                          std::max({1., std::abs(a), std::abs(b)});
}

bool near(Real3 a, Real3 b) {
  return near(a.x,b.x) && near(a.y,b.y) && near(a.z,b.z);
}

bool warped_face() {
  const Quad q{{{0.,0.,0.}, {2.,0.,0.}, {2.,2.,1.}, {0.,2.,0.}}};
  const Real3 left{0.,1.,-1.}, right{1.,1.,1.};
  Face f, reverse;
  if (!build_face(q,left,right,f) ||
      !build_face({q[0],q[3],q[2],q[1]},right,left,reverse)) return false;
  if (!near(f.area,{-1.,-1.,4.}) || !near(f.centre,{1.,1.,.25}) ||
      !near(f.coefficient,18./7.) || !near(f.remainder,{-25./7.,-1.,-8./7.}) ||
      !near(reverse.area,{1.,1.,-4.}) || !near(reverse.centre,f.centre) ||
      !near(reverse.coefficient,f.coefficient) ||
      !near(reverse.remainder,{25./7.,1.,8./7.})) return false;
  // The three affine fields x, y, z have jumps 1, 0, 2 and fluxes -1, -1, 4.
  // In particular y has equal cell values, but a nonzero normal derivative.
  const Real3 grad[] = {{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}};
  const double jump[] = {1.,0.,2.}, exact[] = {-1.,-1.,4.};
  for (int i=0; i<3; ++i) {
    if (!near(gradient_flux(f,jump[i],grad[i]),exact[i]) ||
        !near(gradient_flux(reverse,-jump[i],grad[i]),-exact[i])) return false;
  }
  Face bad;
  return !build_face(q,right,left,bad) &&
         !build_face({q[0],q[1],q[3],q[2]},left,right,bad);
}

bool closed_cell() {
  // Six outward faces share one lifted corner. The top face is bilinear.
  const Real3 a{0.,0.,0.}, b{2.,0.,0.}, c{2.,2.,0.}, d{0.,2.,0.};
  const Real3 e{0.,0.,2.}, f{2.,0.,2.}, g{2.,2.,3.}, h{0.,2.,2.};
  const Quad faces[] = {{a,d,c,b},{e,f,g,h},{a,b,f,e},
                        {b,c,g,f},{c,d,h,g},{d,a,e,h}};
  const Real3 owner{1.,1.,1.125};
  const Real3 other[] = {{1.,1.,-1.},{1.,1.,3.},{1.,-1.,1.},
                         {3.,1.,1.},{1.,3.,1.},{-1.,1.,1.}};
  Real3 sum{};
  for (int i=0; i<6; ++i) {
    Face face;
    if (!build_face(faces[i],owner,other[i],face)) return false;
    sum.x+=face.area.x;
    sum.y+=face.area.y;
    sum.z+=face.area.z;
  }
  return near(sum,{});
}
}  // namespace

int main() {
  if (!warped_face()) {
    std::fputs("warped face orientation or affine flux failed\n",stderr);
    return 1;
  }
  if (!closed_cell()) {
    std::fputs("closed cell area sum failed\n",stderr);
    return 1;
  }
  std::puts("mesh metric: warped face, reversal, affine x/y/z flux and closed cell passed");
}
