// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "supersonic_transport_detail.hpp"

#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace hundun::detail {

// A constant parent value sits half a fine spacing too far from an
// interface. Reconstruct the missing fine ghost at its own centre. Never
// replace a same-level neighbor or touch the accepted valid averages.
void GasHierarchy::prolong(unsigned s) {
  auto& level=levels[1];
  auto& data=level.stage(s);
  data.FillBoundary(Geom(1).periodicity());
  const auto& g=Geom(0);
  auto& parents=level.parents;
  // The same donor supplies the carrier, sample deviations and root history.
  // A previous filter pass may have used this workspace for other moments.
  parents.ParallelCopy(levels[0].stage(s),0,0,columns,0,parents.nGrow(),g.periodicity());
  const auto r=refRatio(0);
  const auto ns=std::size_t(width-5);
  for(ax::MFIter m(data);m.isValid();++m) {
    const auto mask=level.support.const_array(m);
    const auto coarse=parents.const_array(m);
    const auto fine=data.array(m);
    for(ax::BoxIterator it(m.fabbox());it.ok();++it) {
      const auto i=it();
      if(mask(i)!=0) continue;
      const auto p=ax::coarsen(i,r);
      // At 2:1 a virtual fine centre is one quarter of a coarse spacing
      // away along each active axis. Use one set of convex weights for
      // all densities, momentum, E and pressure. An unbounded virtual
      // neighbour may otherwise export a constituent absent in the parent.
      double fraction[3]{};
      if(input.amr.thermal_moment) {
        for(int d=0;d<3;++d) {
          if(r[d]==1) continue;
          const auto e=ax::IntVect::TheDimensionVector(d);
          const double shift=(i[d]-r[d]*p[d]+.5)/r[d]-.5;
          const auto j=shift>0.?p+e:p-e;
          if(!g.isPeriodic(d) && (j[d]<0 || j[d]>g.Domain().bigEnd(d))) continue;
          double scale=1.;
          auto bound=[&](double center,double other) {
            if(other>2.*center) scale=std::min(scale,center/(other-center));
          };
          long double last=coarse(p,0),next=coarse(j,0);
          for(int k=5;k<width;++k) {
            const double a=coarse(p,k),b=coarse(j,k);
            bound(a,b);
            last-=a;
            next-=b;
          }
          // The residual of a sum of partial densities can be a few
          // ulps even when both balance species are identically absent.
          if(next>8.*std::numeric_limits<double>::epsilon()*coarse(j,0))
            bound(std::max(0.,double(last)),double(next));
          fraction[d]=shift*scale;
        }
      }
      bool blocked[3]{};
      if(!input.fluid_marker.empty()) {
        const bool center=solid(0,p);
        for(int d=0;d<3;++d) {
          const auto e=ax::IntVect::TheDimensionVector(d);
          blocked[d]=center || solid(0,p-e) || solid(0,p+e);
        }
      }
      auto slope=[&](auto read) {
        const double center=read(p);
        double value=center;
        for(int d=0;d<3;++d) {
          if(r[d]==1 || blocked[d]) continue;
          const auto e=ax::IntVect::TheDimensionVector(d);
          const double shift=(i[d]-r[d]*p[d]+.5)/r[d]-.5;
          if(input.amr.thermal_moment) {
            if(fraction[d]) value+=std::abs(fraction[d])*(read(fraction[d]>0.?p+e:p-e)-center);
            continue;
          }
          if(!g.isPeriodic(d) && (p[d]==0 || p[d]==g.Domain().bigEnd(d))) continue;
          const double lo=center-read(p-e),hi=read(p+e)-center;
          if((lo>0. && hi>0.) || (lo<0. && hi<0.)) {
            const double step=std::abs(lo)<std::abs(hi)?lo:hi;
            value+=shift*step;
          }
        }
        return value;
      };
      for(int k=0;k<width;++k) fine(i,k)=slope([&](const auto& j){return coarse(j,k);});
      if(ns && input.grid.reaction && !input.amr.thermal_moment) {
        // Limiting rho and the independent partial densities separately
        // can create a missing species. Limit the dependent component on
        // the same stencil. Use these shares only in the ghost, never in
        // an accepted average or in the conservative face flux balance.
        double all=slope([&](const auto& j){
          long double v=coarse(j,0);
          for(int k=5;k<width;++k) v-=coarse(j,k);
          return std::max(0.,double(v));
        });
        for(int k=5;k<width;++k) all+=fine(i,k);
        if(all>0. && all!=fine(i,0)) {
          const double scale=fine(i,0)/all;
          for(int k=5;k<width;++k) fine(i,k)*=scale;
        }
      }
      // A limited slope in each component does not imply positive internal
      // energy or a valid dependent species. Reject just this ghost trace.
      GasRecovery q{};
      if(ns) q.primitive.fractions={scratch.data()+ns,ns};
      bool valid=true;
      if(input.amr.thermal_moment) {
        // Only a trace, never an accepted parent. Sample the pressure
        // at the same physical point as the partial densities.
        const double pi=slope([&](const auto& j){
          if(!input.gas.recover(cell(coarse,j,{scratch.data(),ns},true),q)) valid=false;
          return q.primitive.pressure_pa;
        });
        for(int k=5;k<width;++k) scratch[k-5]=fine(i,k)/fine(i,0);
        valid=valid && thermal_difference(fine(i,0),{scratch.data(),ns},pi,
                                           internal_density(fine,i),fine(i,width));
      }
      if(!valid || !input.gas.recover(cell(fine,i,{scratch.data(),ns},input.amr.thermal_moment),q)) {
        for(int k=0;k<columns;++k) fine(i,k)=coarse(p,k);
      } else if(input.amr.pdf.fields) {
        // The donor is piecewise constant in specific deviations and
        // root moments. Its conserved densities follow the ghost density.
        const double ratio=fine(i,0)/coarse(p,0);
        for(int k=sample_begin();k<columns;++k) fine(i,k)=ratio*coarse(p,k);
      }
    }
  }
}

// Keep a compact halo around this block. A physical wall may cut the halo,
// but decomposition seams and periodic images are ordinary neighbors.
bool GasHierarchy::decode(int lev,unsigned s,const ax::MFIter& m,MeshBlock& view,
                          GasGrid& grid,bool cached) {
  const auto& g=Geom(lev);
  auto region=m.fabbox();
  for(int d=0;d<3;++d) if(!g.isPeriodic(d)) {
    const int top=g.Domain().bigEnd(d);
    region.setSmall(d,std::max(0,region.smallEnd(d)));
    region.setBig(d,std::min(top,region.bigEnd(d)));
    if(region.smallEnd(d)==0) grid.ports[2*d]=input.grid.ports[2*d];
    if(region.bigEnd(d)==top) grid.ports[2*d+1]=input.grid.ports[2*d+1];
  }
  view=block_view(m.validbox(),region,g);
  const auto data=levels[lev].stage(s).const_array(m);
  const auto ns=std::size_t(width-5);
  traces.resize(region.numPts());
  if(!input.fluid_marker.empty()) {
    labels.resize(traces.size());
    grid.labels={labels.data(),labels.size()};
    grid.solids={input.solids.data(),input.solids.size()};
  }
  fractions.resize(ns*traces.size());
  if(input.amr.kapila) streams.resize(traces.size());
  if(multi_material || !bounds.empty()) material.resize(traces.size());
  if(input.amr.thermal_moment) balance_mass.resize(traces.size());
  using P=LevelProjection;
  const auto cache=cached?levels[lev].projection.field.const_array(m):ax::Array4<const double>{};
  const auto same=cached && lev?levels[lev].support.const_array(m):ax::Array4<const int>{};
  const auto near=ax::grow(m.validbox(),1);
  // The MUSCL face stencil reaches two cells along its own axis.
  // A viscous flux or eddy limit needs gradients at the adjacent cell,
  // hence at most one additional axial neighbour of that cell.
  const auto& valid=m.validbox();
  bool compact=cached && input.control.scheme==GasScheme::muscl && !input.amr.kapila &&
               !multi_material && bounds.empty() && !input.amr.orifice.last;
  for(const auto& port:grid.ports) if(port.wall_law!=GasWallLaw::resolved) compact=false;
  // A compact stencil reaches the second layer on axis only.
  const bool extended=compact && input.amr.nested && halo>=2;
  const auto outer=extended?levels[lev].work[1].const_array(m):ax::Array4<const double>{};
  gradient_cells.clear();
  const bool virtual_cells=input.amr.thermal_moment && lev && levels[lev].support.isDefined();
  const auto support=virtual_cells?levels[lev].support.const_array(m):ax::Array4<const int>{};
  const auto coarse=virtual_cells?levels[lev].parents.const_array(m):ax::Array4<const double>{};
  for(ax::BoxIterator it(region);it.ok();++it) {
    const auto i=view.offset(tuple(it()));
    if(compact) {
      int distance=0;
      for(int d=0;d<3;++d)
        distance+=std::max(0,std::max(valid.smallEnd(d)-it()[d],it()[d]-valid.bigEnd(d)));
      if(distance>2) continue;
      if(distance<=1 && input.grid.transport) gradient_cells.push_back(i);
    }
    if(grid.labels.data) labels[i]=solid(lev,it())?1:0;
    if(input.amr.kapila) {
      if(!stream_state(data,it(),{ns?fractions.data()+ns*i:nullptr,ns},traces[i],streams[i]))
        return false;
      if(m.validbox().contains(it())) {
        const auto beta=levels[lev].expansion.array(m);
        for(int j=0;j<2;++j) beta(it(),j)=streams[i].weight[j];
      }
      continue;
    }
    // Only direct copies of an unchanged gas may use the donor EOS.
    // Interpolation and composition repair require the original inversion.
    const bool local=cached && near.contains(it());
    const auto& from=local?cache:outer;
    const int eos=local?int(P::eos):0;
    if((local || extended) && (!lev || same(it())) && from(it(),eos+1)>0.) {
      const auto j=it();
      const double rho=data(j,0);
      auto* y=ns?fractions.data()+ns*i:nullptr;
      for(std::size_t k=0;k<ns;++k) y[k]=data(j,5+int(k))/rho;
      traces[i]={rho,from(j,eos),from(j,eos+1),
                 {data(j,1)/rho,data(j,2)/rho,data(j,3)/rho},
                 data(j,4),from(j,local?int(P::sound):3),from(j,eos+2),{y,ns}};
      continue;
    }
    GasRecovery q{};
    if(ns) q.primitive.fractions={fractions.data()+ns*i,ns};
    const auto u=cell(data,it(),{scratch.data(),ns},input.amr.thermal_moment);
    if(!input.gas.recover(u,q)) return false;
    traces[i]=gas_face(u,q);
    if((multi_material || !bounds.empty()) && !material_state(traces[i],data(it(),width),material[i])) return false;
    if(!input.amr.thermal_moment) continue;
    if(virtual_cells && !support(it())) {
      // A fine-owned face spends the coarse cell's inventory. Independent
      // interpolation and division must not recreate a missing species,
      // even on a first-order replay. Use the parent's EOS summation order.
      const auto p=ax::coarsen(it(),refRatio(0));
      const double rho=coarse(p,0);
      double sum{};
      for(int k=5;k<width;++k) sum+=coarse(p,k)/rho;
      balance_mass[i]=last_trace(traces[i],rho*std::max(0.,1.-sum),rho);
    } else balance_mass[i]=last_density(traces[i]);
    if(m.validbox().contains(it())) {
      const auto raw=levels[lev].thermal.array(m);
      raw(it(),current_pressure)=q.primitive.pressure_pa;
      raw(it(),current_last)=balance_mass[i];
      if(!s) {
        raw(it(),start_pressure)=raw(it(),current_pressure);
        raw(it(),start_last)=raw(it(),current_last);
      }
    }
  }
  grid.cells=view.extent;
  grid.spacing=view.spacing;
  if(face_pressure && !local_ports(lev,region,grid)) return false;
  auto* tr=input.grid.transport;
  if(!tr) return true;
  grid.transport=tr;
  if(!wall_map.faces.empty()) bind_wall_zones(lev,region,view);
  tr->gradient.resize(traces.size());
  if(tr->les()) tr->eddy.resize(traces.size());
  Span<const std::size_t> selected{};
  if(compact) selected={gradient_cells.data(),gradient_cells.size()};
  return tr->allocate_walls(grid,traces.size()) &&
         tr->prepare(grid,traces.data(),s+1,selected) &&
         (!tr->wall_model || tr->sample_walls(input.gas,grid,traces.data()));
}

double GasHierarchy::block_rate(int lev,const ax::MFIter& m,const MeshBlock& view,const GasGrid& grid) {
  auto& stats=limits[lev];
  double max_rate{};
  const double invalid=std::numeric_limits<double>::infinity();
  const auto n=tuple(Geom(lev).Domain().size());
  for(ax::BoxIterator it(m.validbox());it.ok();++it) {
    const auto k=view.offset(tuple(it()));
    if(grid.solid(k)) continue;
    const auto& q=traces[k];
    const double wave=gas_rate(n,view.spacing,q.velocity,q.sound_speed);
    double diffusion{};
    if(grid.transport && !grid.transport->rate(grid,q,diffusion,k)) {max_rate=invalid;break;}
    stats.acoustic=std::max(stats.acoustic,wave);
    stats.diffusivity=std::max(stats.diffusivity,diffusion);
    if(input.pressure_window().staged_waves())
      stats.advection_diffusion=std::max(stats.advection_diffusion,
                                        gas_rate(n,view.spacing,q.velocity,0.)+diffusion);
    max_rate=std::max(max_rate,wave+diffusion);
  }
  return max_rate;
}

// Combine wave and diffusion rates in each cell before taking the maximum.
double GasHierarchy::transport_rate(int lev,unsigned s) {
  limits[lev]={};
  double max_rate{};
  const double invalid=std::numeric_limits<double>::infinity();
  for(ax::MFIter m(levels[lev].stage(s));m.isValid();++m) {
    GasGrid grid{};
    MeshBlock view{};
    if(!decode(lev,s,m,view,grid)) {max_rate=invalid;break;}
    // The accepted state stays unchanged across global retries.
    if(!s && !levels[lev].after_reaction && levels[lev].mixing.isDefined())
      record_eddy(lev,m,view,0);
    max_rate=std::max(max_rate,block_rate(lev,m,view,grid));
  }
  const double start=MPI_Wtime();
  ax::ParallelDescriptor::ReduceRealMax(max_rate);
  reduction(start);
  return max_rate;
}

void GasHierarchy::record_transport(int lev,const ax::MFIter& m,const MeshBlock& view,
                                     const GasGrid& grid) {
  const bool masked=lev<finestLevel();
  const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
  const auto& g=Geom(lev);
  auto& a=trial[lev];
  const auto& tr=*grid.transport;
  a.acoustic=limits[lev].acoustic;
  a.diffusivity=limits[lev].diffusivity;
  for(ax::BoxIterator it(m.validbox());it.ok();++it) {
    const auto i=it();
    if(masked && !active(i)) continue;
    const auto k=view.offset(tuple(i));
    if(grid.solid(k)) continue;
    const auto& q=traces[k];
    if(tr.les()) a.eddy=std::max(a.eddy,tr.eddy[k]);
    const auto v=q.velocity;
    const double mass=q.density*view.volume();
    a.volume+=view.volume();
    a.mass+=mass;
    a.energy+=.5*mass*(v.x*v.x+v.y*v.y+v.z*v.z);
    for(int d=0;d<3;++d) {
      a.momentum[d]+=mass*component(v,d);
      if(g.isPeriodic(d) || g.Domain().length(d)==1) continue;
      const bool high=i[d]==g.Domain().bigEnd(d);
      if(!high && i[d]!=0) continue;
      const auto side=2*d+high;
      const auto& p=grid.port(side,k);
      if(p.kind!=GasPortKind::no_slip) continue;
      const auto distance=p.wall_law==GasWallLaw::resolved?
          .5*component(view.spacing,d):tr.wall_at(grid,k,side).height;
      a.area+=view.area(d);
      a.sample+=view.area(d)*distance;
    }
  }
}

void LevelTransport::add(const LevelTransport& a,double time) {
  volume+=a.volume*time;
  mass+=a.mass*time;
  energy+=a.energy*time;
  for(unsigned j=0;j<3;++j) momentum[j]+=a.momentum[j]*time;
  area+=a.area*time;
  sample+=a.sample*time;
  heat+=a.heat*time;
  work+=a.work*time;
  eddy=std::max(eddy,a.eddy);
  defect=std::max(defect,a.defect);
  enthalpy=std::max(enthalpy,a.enthalpy);
  acoustic=std::max(acoustic,a.acoustic);
  diffusivity=std::max(diffusivity,a.diffusivity);
}

std::string GasHierarchy::transport_rows(std::uint64_t step,double time) const {
  std::ostringstream text;
  text<<std::setprecision(17);
  // The just accepted fluxes were evaluated on the pre-regrid levels.
  const double dt=run.step.dt;
  for(int l=0;l<=maxLevel();++l) {
    const auto& a=transport[l];
    double sum[]{a.volume,a.mass,a.energy,a.momentum[0],a.momentum[1],a.momentum[2],
                 a.area,a.sample,a.heat,a.work};
    double peak[]{a.eddy,a.defect,a.enthalpy,a.diffusivity,a.acoustic};
    ax::ParallelDescriptor::ReduceRealSum(sum,10);
    ax::ParallelDescriptor::ReduceRealMax(peak,5);
    if(run.rank || !(sum[0]>0.)) continue;
    const double kinetic=(sum[2]-.5*(sum[3]*sum[3]+sum[4]*sum[4]+sum[5]*sum[5])/sum[1])/dt;
    const auto h=spacing(Geom(l));
    text<<step<<','<<time<<','<<l<<','<<h.x<<','<<h.y<<','<<h.z<<','<<sum[0]/dt<<','
        <<sum[1]/dt<<','<<kinetic<<','<<peak[0]<<','<<(sum[6]?sum[7]/sum[6]:0.)
        <<','<<sum[8]<<','<<sum[9]<<','<<peak[1]<<','<<peak[2]<<','<<peak[3]<<','<<peak[4]<<'\n';
  }
  return text.str();
}

}  // namespace hundun::detail
