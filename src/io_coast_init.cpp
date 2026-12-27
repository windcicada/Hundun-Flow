// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_init_detail.hpp"

#include "bc_coast_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_transport_detail.hpp"
#include "flow_velocity_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace hundun::detail {

void seed_coast_thermal(CoastBlock& a, const CoastBoundary& bc) {
  if (a.n<=0 || a.n>INT32_MAX/a.pdf.patch_width()) throw std::runtime_error("COAST state dimensions");
  const auto* inlet=a.arrays.at("inlet").get<int>(a.n);
  auto field=[&](const char* key, int count) {
    return a.has(key) ? a.arrays.at(key).get<float>(count) : a.arrays[key].allocate<float>(count);
  };
  auto* t=field("temp",a.n);
  auto* rho=field("rho",a.n);
  auto* tf=field("field_temperature",a.pdf.groups*a.n);
  auto* rf=field("field_density",a.pdf.groups*a.n);
  for (int p=0;p<a.n;++p) {
    const auto& state=inlet[p] ? bc.fuel : bc.initial;
    t[p]=state[a.pdf.flow+a.pdf.scalars];
    rho[p]=state[a.pdf.patch_width()-1];
    if (!(t[p]>0 && rho[p]>0 && std::isfinite(t[p]) && std::isfinite(rho[p])))
      throw std::runtime_error("COAST initial inlet thermodynamics");
    std::fill_n(tf+a.pdf.groups*p,a.pdf.groups,t[p]);
    std::fill_n(rf+a.pdf.groups*p,a.pdf.groups,rho[p]);
  }
}

bool prepare_coast_scalars(CoastBlock& a) {
  const PdfLayout box{a.nx,a.ny,a.nz};
  const int n=a.n;
  PredictorBoundary bc{};
  float* f=nullptr;
  float* pressure=nullptr;
  bool valid=true;
  try {
    if (a.nx<2 || a.ny<2 || a.nz<2 || a.nx>100000 || a.ny>100000 || a.nz>100000 ||
        (a.nx+4LL)*(a.ny+4LL)*(a.nz+4LL)>INT32_MAX/a.pdf.patch_width() || n!=box.cells())
      throw std::runtime_error("COAST scalar dimensions");
    f=a.arrays.at("f").get<float>(a.pdf.state_width()*n);
    pressure=a.arrays.at("p").get<float>(n);
    const char* masks[]={"ibs","ibn","ibw","ibe","ibl","ibr"};
    const char* tables[]={"fsth","fnth","fwst","fest","flft","frht"};
    const int size[]={a.nx+4,a.ny+4,a.nz+4};
    bc.box=box;
    bc.coordinate={a.arrays.at("x").get<float>(n),a.arrays.at("y").get<float>(n),
                   a.arrays.at("z").get<float>(n)};
    bc.fluid=a.arrays.at("imbflag").get<int>(n);
    bc.fields=a.pdf.patch_width();
    for (int side=0;side<6;++side) {
      const int area=n/size[side/2];
      bc.marker[side]=a.arrays.at(masks[side]).get<int>(area);
      auto* values=a.arrays.at(tables[side]).get<float>(area*bc.fields);
      bc.data[side]=values;
      // start_pdf takes the scalar boundary data from physical field one.
      for (int i=0;i<area;++i) {
        auto* row=values+i*bc.fields;
        for (int field=0;field<a.pdf.groups;++field)
          if (field!=1) std::copy_n(row+a.pdf.first_physical(),a.pdf.components,
                                    row+a.pdf.flow+field*a.pdf.components);
      }
    }
    bc.faces([&](int,int,int,int,int mark) {
      if (mark!=-100 && mark!=-1 && mark!=-2 && mark!=-5 && mark!=-6) valid=false;
    });
  } catch (const std::exception&) {
    valid=false;
  }
  if (!a.minimum(valid ? 1.f : 0.f)) return false;

  // For a new blended inlet, the old physical archive can still carry a
  // pure CH4 stream. Prescribe just its inlet owners before halo exchange
  // and moment recovery. Otherwise the first auxiliary reset and the
  // stochastic gradients on neighboring ranks would see the old fuel.
  // Native continuation already holds its own accepted, signed history.
  if (a.has("inlet_blend")) {
    const auto* fuel=a.f("inlet_blend");
    const auto* inlet=a.i("inlet");
    a.each([&](int p,int,int,int) {
      if (!inlet[p]) return;
      f[4*n+p]=1.f;
      f[5*n+p]=fuel[7];
      for (int slot=a.pdf.first_physical();slot<a.pdf.flow+a.pdf.scalars;++slot) f[slot*n+p]=fuel[(slot-a.pdf.first_physical())%a.pdf.components];
    });
  }
  // Pressure is absolute. Only the processor interfaces need refreshing.
  a.exchange(pressure,2,a.liquid!=nullptr || a.aligned_gas());
  std::fill_n(f+a.pdf.flow*n,a.pdf.components*n,0.f);
  std::fill_n(f+(a.pdf.flow+a.pdf.scalars)*n,n,0.f);
  for (int slot=a.pdf.first_physical();slot<a.pdf.flow+a.pdf.scalars;++slot) {
    auto* scalar=f+slot*n;
    auto face=[&](int side,int i,int p,int q,int mark) {
      if (mark==-1) scalar[q]=bc.data[side][bc.fields*i+slot];
      else if (mark!=-100) scalar[q]=scalar[p];
    };
    bc.faces(face);
    if (a.aligned_gas()) bc.edges(scalar);
    a.exchange(scalar,2,a.aligned_gas());
    bc.faces(face);
    if (!a.aligned_gas()) bc.edges(scalar);
  }
  return true;
}

}  // namespace hundun::detail
#endif
