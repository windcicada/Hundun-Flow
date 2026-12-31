// SPDX-License-Identifier: Apache-2.0
#include "spray_block_detail.hpp"
#include "bc_markers_detail.hpp"
#include "mesh_crossing_detail.hpp"

namespace hundun::detail::metric {
namespace {
constexpr Status bad{StatusCode::invalid_plan,10408};
Real3 real3(const spray::Vector3& x) noexcept { return {x[0],x[1],x[2]}; }
}

Status BlockCloud::attach(const Selection& ports,const std::vector<GasFace>& face,
                          GasPhaseView phase,bool reversible) noexcept {
  if(!phase || !sites.cells().mapped() || ports.size()!=sites.grid().node.size() ||
     face.size()!=ports.size() || !phase.identity->composition_fingerprint ||
     phase.independent.size>=255) return bad;
  bool seen[255]{};
  seen[phase.closure]=true;
  for(std::size_t i=0;i<phase.independent.size;++i) {
    const auto k=phase.independent.data[i];
    if(k>phase.independent.size || seen[k]) return bad;
    seen[k]=true;
  }
  ports_=&ports;
  face_=&face;
  phase_=phase;
  reversible_=reversible;
  return {};
}

Status BlockCloud::inventory(Span<portable::ExchangeCell> cells,double& speed,
                             std::size_t vapor,const VaporInventory* source) const noexcept {
  if(!face_ || cells.size!=sites.cells().local_size()) return bad;
  if(reversible_!=bool(source) ||
     (source && !source->valid(cells.size,phase_.independent.size))) return bad;
  std::size_t slot=0;
  while(slot<phase_.independent.size && phase_.independent.data[slot]!=vapor) ++slot;
  if(slot==phase_.independent.size && phase_.closure!=vapor) return bad;
  for(std::size_t i=0;i<cells.size;++i) {
    auto& c=cells.data[i];
    c.global_cell=sites.cells().first()+i;
    const int p=sites.cell(c.global_cell);
    const auto& state=(*face_)[p];
    c.volume_m3=sites.grid().volume[p];
    c.active=true;
    c.gas_mass_kg=state.density*c.volume_m3;
    if(!(c.gas_mass_kg>0.) || !std::isfinite(c.gas_mass_kg)) return bad;
    if(source) {
      double limit{};
      if(!source->available(i,phase_.independent.size,slot,limit))
        return {StatusCode::rejected_step,10262};
      c.vapor_species=vapor;
      c.vapor_mass_kg=limit*c.volume_m3;
    }
    const double u[]{state.velocity.x,state.velocity.y,state.velocity.z};
    for(int d=0;d<3;++d) {
      c.gas_momentum_kg_m_per_s[d]=c.gas_mass_kg*u[d];
      if(!std::isfinite(c.gas_momentum_kg_m_per_s[d])) return bad;
      speed=std::max(speed,std::abs(u[d]));
    }
  }
  return {};
}

spray::detail::ParcelGasSample BlockCloud::sample(
    const spray::SprayParcelState& drop,double,spray::detail::ParcelPass,
    portable::Revision r,double* y,std::size_t capacity) const noexcept {
  spray::detail::ParcelGasSample result;
  if(!face_ || revision_!=r || !y || capacity<=phase_.independent.size) return result;
  const int p=sites.cell(drop.owner_global_cell);
  if(p<0) return result;
  // A trial may extend beyond the face. The event integrator truncates and
  // recomputes the interval before the next cell (possibly remote) is sampled.
  const auto& f=(*face_)[p];
  if(!(f.pressure_pa>0.) || !std::isfinite(f.pressure_pa) || !(f.density>0.) ||
     f.fractions.size!=phase_.independent.size || !f.fractions.data) return result;
  double sum=0.;
  for(std::size_t j=0;j<f.fractions.size;++j) {
    const double v=f.fractions.data[j];
    if(!(v>=0. && v<=1.)) return result;
    y[phase_.independent.data[j]]=v;
    sum+=v;
  }
  if(sum>1.) return result;
  y[phase_.closure]=1.-sum;
  const auto u=f.velocity;
  const double h=(f.energy_density+f.pressure_pa)/f.density-.5*dot(u,u);
  if(!std::isfinite(h)) return result;
  result.status=portable::Status::success;
  result.revision=r;
  result.pressure_pa=f.pressure_pa;
  result.enthalpy_j_per_kg=h;
  result.velocity_m_per_s={u.x,u.y,u.z};
  result.composition_fingerprint=phase_.identity->composition_fingerprint;
  result.species_count=f.fractions.size+1;
  result.reversible=reversible_;
  return result;
}

spray::detail::ParcelEventQueryReport BlockCloud::query(
    const spray::SprayParcelState& a,const spray::SprayParcelState& b,double t0,double t1,
    spray::detail::ParcelPass,portable::Revision r) const noexcept {
  using spray::detail::ParcelEventKind;
  spray::detail::ParcelEventQueryReport result;
  result.revision=r;
  if(!ports_ || revision_!=r || !(t1>=t0)) return result;
  const int p=sites.cell(a.owner_global_cell);
  if(p<0) return result;
  const auto& g=sites.grid();
  const auto x=first_exit(g,p,real3(a.position_m),real3(b.position_m));
  if(!x.valid) return result;
  if(x.hit) {
    auto& face=result.events[0];
    face.identity=6*a.owner_global_cell+unsigned(x.side);
    face.elapsed_time_s=x.fraction==1. ? t1 : t0+x.fraction*(t1-t0);
    face.has_contact_position=true;
    face.contact_position_m={x.point.x,x.point.y,x.point.z};
    const int q=p+g.step(x.side);
    if(ports_->zone(p,x.side)>=0) {
      face.kind=ParcelEventKind::physical_outlet;
    } else if(g.site[q]!=Site::exterior && g.wet[q]) {
      face.kind=ParcelEventKind::internal_cell_crossing;
      face.next_global_cell=sites.id(q);
      if(face.next_global_cell==UINT64_MAX || face.next_global_cell==a.owner_global_cell)
        return result;
      face.handoff=g.site[q]==Site::partition;
    } else {
      face.kind=ParcelEventKind::wall_collision;
      face.wall_normal={-x.normal.x,-x.normal.y,-x.normal.z};
    }
    result.count=1;
  }
  result.available=true;
  return result;
}
}  // namespace hundun::detail::metric
