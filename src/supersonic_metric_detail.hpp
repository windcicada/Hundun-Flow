// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_faces_detail.hpp"
#include "discrete_convection_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

namespace hundun::detail::metric {

struct GasWork {
  // Ghost fractions point into trace.receive, which must stay alive
  // until the flux exchange completes.
  Workspace trace,flux;
  Convection convection;
  std::uint64_t reduced{},extensions{},shared{},shared_reduced{};
};

inline void traces(MPI_Comm comm,const Block& b,const Interface& join,
                   std::size_t ns,GasFace* cells,Workspace& trace) {
  halos(comm,b,join,9+int(ns),trace,[&](int p,double* a) {
    const auto& v=cells[p];
    a[0]=v.density; a[1]=v.pressure_pa; a[2]=v.temperature_k;
    a[3]=v.velocity.x; a[4]=v.velocity.y; a[5]=v.velocity.z;
    a[6]=v.energy_density; a[7]=v.sound_speed; a[8]=v.gamma;
    if (ns) std::copy_n(v.fractions.data,ns,a+9);
  },[&](int p,const double* a) {
    cells[p]={a[0],a[1],a[2],{a[3],a[4],a[5]},a[6],a[7],a[8],{ns?a+9:nullptr,ns}};
  });
}

// One owner computes the final flux per unit area. After the signed
// entries, both cells receive the same nonnegative wave and optional
// diffusion contributions. The latter already includes the area.
template<class Complete,class Add>
[[nodiscard]] bool gas_faces(MPI_Comm comm,const Block& b,const Interface& join,
                            const SupersonicGas& gas,GasWave wave,GasFace* cells,
                            GasWork& memory,bool diffusive,Complete complete,Add add) {
  const auto ns=gas.thermo().independent_species_count();
  memory.reduced=memory.extensions=memory.shared=memory.shared_reduced=0;
  auto evaluate=[&](const Panel& f,double* r) {
    const auto s=f.face.area;
    const double a=std::sqrt(dot(s,s));
    const Real3 n{s.x/a,s.y/a,s.z/a};
    const auto& l=cells[f.p];
    GasFlux flux;
    flux.species={ns?r+5:nullptr,ns};
    if (b.wet[f.q]) {
      const auto& h=cells[f.q];
      auto& conv=memory.convection;
      if(conv.width) {
        const auto pair=conv.pair(gas.thermo(),b,f,cells);
        if(!gas_interface(gas,wave,n,pair.left,pair.right,!pair.first_order,l,h,flux)) return false;
        conv.record(b.site[f.q]==Site::partition,pair,flux.fallback!=GasFallback::none);
      } else if(!gas_interface(gas,wave,n,l,h,false,l,h,flux)) return false;
      if (b.site[f.q]==Site::partition) {
        ++memory.shared;
        memory.shared_reduced+=flux.fallback!=GasFallback::none;
      }
    }
    double diffusion{};
    if ((diffusive || !b.wet[f.q]) && !complete(f,n,l,flux,memory.extensions,diffusion))
      return false;
    if (diffusive) {
      if (!(diffusion>=0.) || !std::isfinite(diffusion)) return false;
      r[6+ns]=diffusion;
    }
    memory.reduced+=flux.fallback!=GasFallback::none;
    r[0]=a*flux.mass;
    r[1]=a*flux.momentum.x;
    r[2]=a*flux.momentum.y;
    r[3]=a*flux.momentum.z;
    r[4]=a*flux.energy;
    for (std::size_t k=0;k<ns;++k) r[5+k]*=a;
    r[5+ns]=a*std::max(std::abs(flux.left_speed),std::abs(flux.right_speed));
    for (std::size_t k=0;k<6+ns;++k) if (!std::isfinite(r[k])) return false;
    return r[5+ns]>0.;
  };
  return sweep(comm,b,join,6+int(ns)+int(diffusive),memory.flux,evaluate,add);
}

template<class Boundary,class Add>
[[nodiscard]] bool inviscid(MPI_Comm comm,const Block& b,const Interface& join,
                            const SupersonicGas& gas,GasWave wave,GasFace* cells,
                            GasWork& memory,Boundary boundary,Add add) {
  traces(comm,b,join,gas.thermo().independent_species_count(),cells,memory.trace);
  return gas_faces(comm,b,join,gas,wave,cells,memory,false,
      [&](const Panel& f,Real3 n,const GasFace& l,GasFlux& flux,std::uint64_t& tails,double&) {
        return boundary(f,n,l,flux,tails);
      },add);
}

struct Signal {
  double pair[3]{},diffusion{};
  void add(int side,double magnitude) noexcept {
    pair[side/2]=std::max(pair[side/2],magnitude);
  }
  double rate(double volume) const noexcept { return (pair[0]+pair[1]+pair[2])/volume; }
};

}  // namespace hundun::detail::metric
