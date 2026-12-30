// SPDX-License-Identifier: Apache-2.0
#include "mesh_hex_detail.hpp"

#include <cmath>
#include <cstdio>

namespace m = hundun::detail::metric;

int main() {
  m::Block b({2,1,1});
  // Trilinear map. The determinant is 1 - x^2/6 + yz/4 - xz^2/12 - xy^2/8 + x^2 yz/24.
  // Integrate directly, without using either normals or divergence.
  auto fill = [&](double sign) {
    for (int k=0;k<=1;++k) for (int j=0;j<=1;++j) for (int i=0;i<=2;++i)
      b.node[b.index(i,j,k)] = {sign*i*(1.+j*k/4.),j+i*k/3.,k+i*j/2.};
  };
  fill(1);
  const int a=b.index(1,1,1), p=b.index(2,1,1);
  m::Cell cells[2]{};
  for (int i=0;i<2;++i) {
    if (!b.cell(a+i,cells[i])) return 1;
    const double xx=i*i+i+1./3.;
    const double v=1.-xx/6.+1./16.-5.*(i+.5)/72.+xx/96.;
    if (std::abs(cells[i].volume-v)>1.e-14 || cells[i].closure>1.e-14) return 2;
  }
  m::Face left,right;
  if (!m::build_face(b.quad(a,1),cells[0].centre,cells[1].centre,left) ||
      !m::build_face(b.quad(p,0),cells[1].centre,cells[0].centre,right)) return 3;
  if (left.area.x!=-right.area.x || left.area.y!=-right.area.y ||
      left.area.z!=-right.area.z || left.coefficient!=right.coefficient) return 4;
  fill(-1);
  if (b.cell(a,cells[0])) return 5;
  std::puts("mesh hex: signed trilinear volume, closure and opposite shared face passed");
}
