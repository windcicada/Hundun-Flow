// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "app.hpp"
#include "bc_scalar_detail.hpp"
#include "bc_patch_inlets_detail.hpp"
#include "chem_material_detail.hpp"
#include "data_ports.hpp"

namespace hundun::detail {

// The fixed-mesh plan owns wet exterior faces and internal gas openings.
// No rank or coordinate search during species transport.
struct PressurePortIndex {
  struct Face {
    unsigned axis;
    Int3 index;
    std::size_t port;
    double scale;
  };
  std::vector<Face> faces;
  std::vector<Real3> forces;
  bool ready{};
};

// Rates belong to one attempted step. A rejected attempt publishes nothing.
struct PressurePorts {
  explicit PressurePorts(PressurePortIndex& index):map(index) {}
  PressurePortIndex& map;
  PortExchange values;
  std::vector<std::string> names;
  std::vector<double> correction;
  const CompiledPatchInlets* patches{};
  Int3 cells{};

  std::size_t slot(unsigned f,Int3 p) const noexcept {
    return patches->port(f,cells,p);
  }

  Status start(const CompiledPatchInlets& layout,const BoundaryPlan& boundary,Int3 n,
               Span<const std::uint8_t> active,GasPhaseView phase,std::size_t fields,bool statistical=false) noexcept try {
    if(!phase || !fields || (!layout.patches.empty() && !layout.inline_windows)) return {};
    patches=&layout;
    cells=n;
    names.clear();
    for(std::size_t k=0;k<phase.independent.size;++k)
      names.push_back(phase.identity->species_names.at(phase.independent.data[k]));
    names.push_back(phase.identity->species_names.at(phase.closure));
    values.resize(6+layout.patches.size(),phase.independent.size);
    values.clear();
    if(statistical) {
      correction.resize(values.rates.size());
      values.species_mass.resize(6+layout.patches.size());
    }
    if(map.ready) return {};
    map.faces.clear();
    map.forces.resize(layout.openings.size());
    for(unsigned f=0;f<6;++f) {
      const BoundaryFacePlan* bc{};
      auto status=boundary.face(static_cast<CartesianFace>(f),bc);
      if(!status) return status;
      if(!bc->local_owner || bc->periodic) continue;
      const unsigned d=f/2;
      const int plane=f%2?(d==0?n.x:d==1?n.y:n.z):0;
      for(int j=0;j<(d==2?n.y:n.z);++j)
        for(int i=0;i<(d==0?n.y:n.x);++i) {
          const Int3 p=d==0?Int3{plane,i,j}:d==1?Int3{i,plane,j}:Int3{i,j,plane};
          auto c=p;
          if(f%2) --(d==0?c.x:d==1?c.y:c.z);
          if(active.size && !active.data[(std::size_t(c.z)*n.y+c.y)*n.x+c.x]) continue;
          map.faces.push_back({d,p,slot(f,p),(f%2?-1.:1.)/double(fields)});
        }
    }
    for(const auto& link:layout.openings) {
      const unsigned side=layout.patches[link.patch].face;
      map.faces.push_back({side/2,link.face,6+link.patch,(side%2?-1.:1.)/double(fields)});
    }
    map.ready=true;
    return {};
  } catch(...) { return {StatusCode::allocation_failure,17861U}; }

  void species(std::size_t k,ConstFaceFluxView flux) noexcept {
    const ConstFaceFieldView q[]{flux.x,flux.y,flux.z};
    if(!patches) return;
    for(const auto& f:map.faces)
      values.row(f.port)[PortExchange::first_species+k]+=f.scale*q[f.axis].unchecked(f.index);
  }

  // PDF pressure passes replace their own estimates, not the preceding
  // physical-field mean transport. Use the actual pressure donor trace.
  void start_pressure(ConstFaceFluxView target) noexcept {
    if(!patches) return;
    std::fill(correction.begin(),correction.end(),0.);
    // The statistical transport can use the step-start flux or follow a
    // pressure remap. Count its carrier once, independent of field count.
    const ConstFaceFieldView q[]{target.x,target.y,target.z};
    auto& mass=values.species_mass;
    std::fill(mass.begin(),mass.end(),0.);
    for(const auto& f:map.faces)
      mass[f.port]+=(f.scale>0.?1.:-1.)*q[f.axis].unchecked(f.index);
  }
  void pressure(std::size_t k,const BoundaryPlan& boundary,ConstFieldView q,
                ConstFieldView velocity,ConstFaceFluxView old,ConstFaceFluxView current) noexcept {
    const ConstFaceFieldView a[]{old.x,old.y,old.z},b[]{current.x,current.y,current.z};
    if(!patches) return;
    for(const auto& f:map.faces) {
      const auto d=f.axis;
      const double dm=b[d].unchecked(f.index)-a[d].unchecked(f.index);
      if(dm==0.) continue;
      auto donor=f.index;
      if(dm>0.) --(d==0?donor.x:d==1?donor.y:donor.z);
      correction[f.port*values.width+PortExchange::first_species+k]+=
          f.scale*dm*scalar_upwind_donor(boundary,q,donor,velocity);
    }
  }

  void publish(DriverConservationReport& report) noexcept {
    for(std::size_t i=0;i<correction.size();++i) values.rates[i]+=correction[i];
    report.local_port_exchange=std::move(values);
    report.local_port_species=std::move(names);
  }
};

} // namespace hundun::detail
