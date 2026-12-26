// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "chem_coast_detail.hpp"

#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>

namespace hundun::detail {
namespace {

// Import is performed on an uncommitted block. Keep existing descriptors
// when the checkpoint layout has already been prepared by the caller.
float* initial(CoastBlock& a, const char* name, int length) {
  if (!a.has(name)) return a.arrays[name].allocate<float>(length);
  auto* data=a.arrays.at(name).get<float>(length);
  std::fill_n(data,length,0.f);
  return data;
}

struct Recovery {
  float *rho{}, *temp{}, *derivative{}, *mean{}, *variance{}, *heat{};
  float *temperature{}, *density{}, *previous{}, *centered{};

  bool restore(CoastBlock& a, const ReactingModel& model) {
    if (a.nx<2 || a.ny<2 || a.nz<2 || a.nx>100000 || a.ny>100000 || a.nz>100000 ||
        (a.nx+4LL)*(a.ny+4LL)*(a.nz+4LL)>INT32_MAX/a.pdf.patch_width()) return false;
    const PdfLayout box{a.nx,a.ny,a.nz};
    const int n=a.n;
    if (n!=box.cells() || a.sy!=a.nx+4 || a.sz!=a.sy*(a.ny+4)) return false;
    auto* f=a.arrays.at("f").get<float>((a.pdf.flow+a.pdf.scalars)*n);
    const auto* pressure=a.arrays.at("p").get<float>(n);
    const auto* flag=a.arrays.at("imbflag").get<int>(n);
    // Slot zero and the outer halo retain the inlet initialization.
    temperature=a.arrays.at("field_temperature").get<float>(a.pdf.groups*n);
    density=a.arrays.at("field_density").get<float>(a.pdf.groups*n);
    initial(a,"field_hdot",a.pdf.groups*n);
    rho=a.arrays.at("rho").get<float>(n);
    temp=a.arrays.at("temp").get<float>(n);
    derivative=initial(a,"drhodp",n);
    previous=initial(a,"rhold",n);
    centered=initial(a,"rhobar",n);
    mean=initial(a,"fsc",a.pdf.components*n);
    if (a.has("fsc2")) variance=initial(a,"fsc2",a.pdf.components*n);
    if (a.has("heat_fg")) heat=initial(a,"heat_fg",n);

    // The fixed-pressure restart also reconstructs slot zero before
    // the first residual scales and time derivative are computed.
    if (!a.archive_absolute) {
      std::fill_n(a.f("dpdt"),n,0.f);
      std::fill_n(a.f("drhodt"),n,0.f);
    }
    using Cell=ReactingFields::Cell;
    bool valid=true;
    box.each(1,[&](const int*,int p,int) {
      if (!valid) return;
      Cell::Scalar auxiliary{};
      Cell::Ensemble fields;
      for (int i=0;i<a.pdf.fields;++i)
        for (int j=0;j<a.pdf.components;++j)
          fields[i][j]=f[(a.pdf.first_physical()+a.pdf.components*i+j)*n+p];

      Cell::Thermal state{};
      // CalcTemperature(1) skips the auxiliary field and precedes moment.
      const double eos=a.archive_absolute ? pressure[p] : model.reference_pressure;
      if (!Cell::refresh(model.thermal,auxiliary,fields,eos,
                         model.reference_pressure,flag[p]==1,state,false)) {
        std::fprintf(stderr,"COAST initial thermal inversion: rank=%d cell=%d\n",a.rank,p);
        valid=false;
        return;
      }
      const bool repaired=state.limited!=0;
      if (!a.archive_absolute) {
        auxiliary=state.carrier.mean;
        if (!Cell::refresh(model.thermal,auxiliary,fields,eos,model.reference_pressure,
                           flag[p]==1,state,true)) {
          valid=false;
          return;
        }
        for (int j=0;j<a.pdf.components;++j) f[(a.pdf.flow+j)*n+p]=auxiliary[j];
        density[a.pdf.groups*p]=state.density[0];
        temperature[a.pdf.groups*p]=state.temperature[0];
      }
      for (int i=0;i<a.pdf.fields;++i) {
        temperature[a.pdf.groups*p+i+1]=state.temperature[i+1];
        density[a.pdf.groups*p+i+1]=state.density[i+1];
        if (repaired || state.limited) f[(a.pdf.first_physical()+a.pdf.species+a.pdf.components*i)*n+p]=fields[i][a.pdf.species];
      }
      temp[p]=state.carrier.temperature;
      // A mechanical-pressure import still recovers at the reference
      // pressure. The finite-storage law starts from the physical inventory.
      rho[p]=(a.archive_absolute || a.acoustic) ? state.carrier.density : state.density[0];
      derivative[p]=(a.archive_absolute || a.acoustic) ? state.drhodp : 0.f;
      for (int j=0;j<a.pdf.components;++j) {
        const float m=state.carrier.mean[j];
        if (!std::isfinite(m)) {
          valid=false;
          return;
        }
        mean[a.pdf.components*p+j]=m;
        if (variance) {
          float square=0.f;
          for (const auto& field : fields) square+=field[j]*field[j];
          variance[a.pdf.components*p+j]=std::max(square/float(a.pdf.fields)-m*m,0.f);
        }
      }
    });
    return valid;
  }

  void synchronize(CoastBlock& a) const {
    auto& comm=a.linear();
    float* thermal[]={derivative,rho,temp,heat};
    comm.exchange(thermal,heat ? 4 : 3,2,1);
    std::copy_n(rho,a.n,previous);
    std::copy_n(rho,a.n,centered);
    std::array<float*,2*JlSpecies::components> channels{};
    int count=0;
    for (auto* values : {mean,variance})
      if (values) for (int j=0;j<a.pdf.components;++j) channels[count++]=values+j;
    comm.exchange(channels.data(),count,2,2,false,a.pdf.components);
  }
};

}  // namespace

bool recover_coast_chemistry(CoastBlock& a, const ReactingModel& model) {
  Recovery state;
  bool valid=false;
  try {
    valid=state.restore(a,model);
  } catch (const std::exception& error) {
    std::fprintf(stderr,"COAST initial state: rank=%d %s\n",a.rank,error.what());
  }
  // No rank enters point-to-point exchanges if any partition failed or
  // optional output channels disagree across the communicator.
  const float channels=valid ? float((state.variance ? 1 : 0)+(state.heat ? 2 : 0)) : -1.f;
  const float minimum=a.minimum(channels);
  if (minimum<0 || minimum!=a.maximum(channels)) return false;
  state.synchronize(a);
  return true;
}

}  // namespace hundun::detail
#endif
