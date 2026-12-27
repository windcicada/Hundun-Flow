// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <iomanip>
#include <sstream>

namespace hundun::detail {

// Full normal stencils and both transverse conversions use true samples
// at this spacing. The prolongated ghost is only a MUSCL neighbor.
bool GasHierarchy::integrate_stencil(int lev,const ax::MFIter& m,const MeshBlock& b,
                                      GasGrid grid,unsigned d) {
  const auto ns=std::size_t(width-5);
  stencil.resize(teno_storage(ns));
  if(lev) {
    const auto mask=levels[lev].support.const_array(m);
    missing.resize(traces.size());
    const ax::IntVect lo(b.lower.x,b.lower.y,b.lower.z);
    const ax::IntVect n(b.extent.x,b.extent.y,b.extent.z);
    for(ax::BoxIterator it(ax::Box(lo,lo+n-ax::IntVect(1)));it.ok();++it)
      missing[b.offset(tuple(it()))]=mask(it())!=1;
    // The line selector tests occupancy only. No physical boundary
    // operator or volume metric ever sees this temporary stencil mask.
    grid.labels={missing.data(),missing.size()};
  }
  const auto n=grid.cells;
  if((n.x>1)+(n.y>1)+(n.z>1)==1) {
    quadrature.clear();
    return true;
  }
  quadrature.resize(2*std::size_t(width)*traces.size());
  line.resize(2*std::size_t(width)*std::max({n.x,n.y,n.z}));
  GasFlux flux{};
  flux.species={ns?scratch.data()+2*ns:nullptr,ns};
  GasSweep sweep{input.gas,grid,input.control,run.step,traces.data(),nullptr,nullptr,nullptr,
                 {ns?scratch.data():nullptr,ns},{ns?scratch.data()+ns:nullptr,ns},
                 flux,nullptr,nullptr};
  sweep.stencil_work={stencil.data(),stencil.size()};
  sweep.quadrature=quadrature.data();
  sweep.line_work=line.data();
  return bool(sweep.integrate_faces(d));
}

bool GasHierarchy::high_flux(int lev,const MeshBlock& view,const ax::IntVect& face,
                              unsigned d,bool marked,GasFlux& f) {
  auto& stats=pass_counts[lev];
  if(marked) {++stats.replay;return false;}
  const auto& g=Geom(lev);
  if(!g.isPeriodic(d) && (face[d]<3 || face[d]+2>=g.Domain().length(d))) {
    ++stats.physical;
    return false;
  }
  const auto e=ax::IntVect::TheDimensionVector(d);
  GasFace q[6];
  for(int j=0;j<6;++j) {
    const auto k=view.offset(tuple(face+(j-3)*e));
    if(lev && missing[k]) {++stats.coarse;return false;}
    q[j]=traces[k];
  }
  const double* adjust=quadrature.empty()?nullptr:
                        quadrature.data()+width*view.offset(tuple(face-e));
  if(adjust && !adjust[0]) adjust=nullptr;
  const auto mode=teno_flux(input.gas,{{q,6},2,d,g.CellSize(d)},
                            {stencil.data(),stencil.size()},f,adjust);
  switch(mode) {
    case TenoChoice::smooth: ++stats.smooth;break;
    case TenoChoice::selected: ++stats.selected;break;
    case TenoChoice::compression: ++stats.compression;return false;
    case TenoChoice::material: ++stats.material;return false;
    case TenoChoice::outflow: ++stats.outflow;return false;
    case TenoChoice::invalid: ++stats.invalid;return false;
  }
  if(adjust) ++stats.integrated;
  return true;
}

void GasHierarchy::Stencil::add(const Stencil& a) noexcept {
  smooth+=a.smooth;
  selected+=a.selected;
  physical+=a.physical;
  coarse+=a.coarse;
  compression+=a.compression;
  material+=a.material;
  outflow+=a.outflow;
  invalid+=a.invalid;
  replay+=a.replay;
  integrated+=a.integrated;
}

std::string GasHierarchy::stencil_rows(std::uint64_t step,double time) const {
  std::ostringstream text;
  text<<std::setprecision(17);
  for(int lev=0;lev<=maxLevel();++lev) {
    const auto& q=counts[lev];
    ax::Long values[]{q.smooth,q.selected,q.physical,q.coarse,q.compression,q.material,
                      q.outflow,q.invalid,q.replay,q.integrated};
    ax::ParallelDescriptor::ReduceLongSum(values,10);
    if(run.rank || std::all_of(values,values+10,[](auto x){ return x==0; })) continue;
    text<<step<<','<<time<<','<<lev;
    for(auto x:values) text<<','<<x;
    text<<'\n';
  }
  return text.str();
}

}  // namespace hundun::detail
