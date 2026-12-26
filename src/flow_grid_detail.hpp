// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "flow_correction_detail.hpp"
#include "pdf_transport_detail.hpp"

namespace hundun::detail {

// Shared pressure geometry for the momentum source and the correction.
// The grid borrows raw field pointers from the lifetime of the step view.
template<class View>
CorrectionGrid flow_grid(View& a) {
  return {{1,a.sy,a.sz},a.n,{a.f("w1"),a.f("w2"),a.f("w3")},
          {a.f("b11"),a.f("b22"),a.f("b33")},{a.f("x"),a.f("y"),a.f("z")},
          a.i("imbflag"),a.f("ajc"),a.f("gam"),a.f("rho"),a.f("drhodp"),
          a.f("drhodt"),a.f("p"),a.dt,a.small,*a.f("uround"),kTvd.selected(a.i("tvd")[3]),
          a.liquid!=nullptr,
          a.liquid && a.acoustic ? CorrectionGrid::Views{a.f("xv"),a.f("yv"),a.f("zv")}
                                 : CorrectionGrid::Views{}};
}

// Boundary planes use the cyclic order (y,z), (z,x), (x,y). Interior
// faces, including partition interfaces, retain the internal marker.
template<class View, class Visit>
void flow_each(View& a, Visit visit) {
  const PdfLayout box{a.nx,a.ny,a.nz};
  const int* patch[] = {a.i("ibs"),a.i("ibn"),a.i("ibw"),a.i("ibe"),a.i("ibl"),a.i("ibr")};
  box.each(0,[&](const int* c,int p,int) {
    const int x=c[0], y=c[1], z=c[2];
    const int i=y+1+(z+1)*(box.ny+4);
    const int j=z+1+(x+1)*(box.nz+4);
    const int k=x+1+(y+1)*(box.nx+4);
    const CorrectionGrid::Marks marks{
      x==0 ? patch[0][i] : -100, x==box.nx-1 ? patch[1][i] : -100,
      y==0 ? patch[2][j] : -100, y==box.ny-1 ? patch[3][j] : -100,
      z==0 ? patch[4][k] : -100, z==box.nz-1 ? patch[5][k] : -100};
    visit(p,marks,std::array<int,3>{x,y,z});
  });
}

}  // namespace hundun::detail
