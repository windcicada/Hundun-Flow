// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_hybrid_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cstdio>

namespace hundun::detail {

namespace {
// The pressure trace and projected volume rate have one orientation.
// The caloric energy of the upwind material already includes formation
// and kinetic energy. No additional pressure flux belongs in the update.
void projected_flux(const ax::Array4<const double>& f,ax::IntVect i,int d,
                    const GasFace& left,const GasFace& right,GasFlux& out) {
  const double u=f(i,LevelProjection::speed);
  const double p=f(i,LevelProjection::traction);
  const auto& q=u>=0.?left:right;
  const double m=q.density*u;
  out.mass=m;
  out.momentum={m*q.velocity.x+(d==0?p:0.),m*q.velocity.y+(d==1?p:0.),
                m*q.velocity.z+(d==2?p:0.)};
  out.energy=PressureFace{p}.volume_energy(u,q.energy_density);
  for(std::size_t k=0;k<out.species.size;++k) out.species.data[k]=m*q.fractions.data[k];
}
} // namespace

FaceWeights face_weights(const GasFace& a,const GasFace& b,int d,GasWave wave,const GasFlux& f) {
  // Use exactly the final fan, including HLLE after a failed star.
  // A star's mass velocity differs from its volume velocity.
  const double sl=f.left_speed,sr=f.right_speed;
  const double ul=component(a.velocity,d),ur=component(b.velocity,d);
  FaceWeights w{};
  auto& [ml,mr,vl,vr]=w;
  if(sl>=0.) ml=vl=ul;
  else if(sr<=0.) mr=vr=ur;
  else if(wave==GasWave::hlle) {
    ml=vl=(sr/(sr-sl))*(ul-sl);
    mr=vr=(-sl/(sr-sl))*(ur-sr);
  } else {
    const double zl=a.density*(sl-ul),zr=b.density*(sr-ur);
    const double sm=(b.pressure_pa-a.pressure_pa+zl*ul-zr*ur)/(zl-zr);
    if(sm>=0.) {ml=f.mass/a.density;vl=sm;}
    else {mr=f.mass/b.density;vr=sm;}
  }
  return w;
}

// Signed mass flux from each donor carrying sample deviations and history.
// Prescribed gas has no fluctuations. A split port still exports the
// interior contribution even if the net HLLE flux happens to vanish.
SampleMass sample_mass(const GasTraces& q,int d,int side,GasWave wave,
                       PortMaterial origin,const GasFlux& flux) {
  if(side && origin==PortMaterial::prescribed) return {};
  if(side && origin==PortMaterial::interior)
    return side>0?SampleMass{flux.mass,0.}:SampleMass{0.,flux.mass};
  if(wave==GasWave::hlle && flux.left_speed<0. && flux.right_speed>0.) {
    const auto w=face_weights(q.left,q.right,d,wave,flux);
    return {side<0?0.:q.left.density*w.mass_left,side>0?0.:q.right.density*w.mass_right};
  }
  return {side<0?0.:std::max(0.,flux.mass),side>0?0.:std::min(0.,flux.mass)};
}

bool GasHierarchy::faces(int lev,unsigned s,bool replay,GasStage clock) {
  const auto start=MPI_Wtime();
  auto& level=levels[lev];
  const auto& g=Geom(lev);
  const auto& domain=g.Domain();
  const auto& state=level.stage(s);
  const auto& c=input.control;
  const auto& gas=input.gas;
  const std::size_t ns=width-5;
  int failure{};
  trial[lev]={};
  double peak{};
  const auto window=input.pressure_window();
  const bool resolved=input.amr.pressure && window.staged_waves();
  const bool check_faces=resolved || input.amr.hybrid;
  if(input.amr.pressure) limits[lev]={};
  if(input.amr.nested) store_faces(lev);
  pass_counts[lev]={};
  const bool high=c.scheme==GasScheme::teno;
  for(ax::MFIter m(state);m.isValid();++m) {
    if(failure) break;
    MeshBlock view{};
    GasGrid grid{};
    if(!decode(lev,s,m,view,grid,input.amr.pressure && !input.amr.thermal_moment)) {failure=1;break;}
    if(input.amr.pressure) {
      peak=std::max(peak,block_rate(lev,m,view,grid));
      if(!window.wave_ok(clock.dt*peak)) {failure=1;break;}
    }
    if(input.grid.transport) record_transport(lev,m,view,grid);
    const bool plate=input.amr.orifice.last!=0;
    if(plate && !wall_load(lev,m,view)) {failure=1;break;}
    if(!input.areas.empty()) {
      const GasDuct duct{input.areas.data(),view.spacing.x};
      const auto load=level.force.array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it)
        load(it())=duct.load(it()[0],traces[view.offset(tuple(it()))].pressure_pa);
    }
    const auto bad=level.bad.const_array(m);
    const bool masked=lev<finestLevel();
    const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
    for(int d=0;d<3 && !failure;++d) {
      if(domain.length(d)==1) continue;
      if(high && !integrate_stencil(lev,m,view,grid,d)) {failure=1;break;}
      const auto e=ax::IntVect::TheDimensionVector(d);
      const auto dst=level.flux[d].array(m);
      const auto own=level.owner[d]->const_array(m);
      const auto lag=input.amr.nested?level.projection.previous[d].array(m):ax::Array4<double>{};
      const auto normal=MeshBlock::normal(d);
      const auto read=[&](ax::IntVect i) {
        const int side=g.isPeriodic(d)?0:i[d]<0?-1:i[d]>domain.bigEnd(d)?1:0;
        if(!side) return traces[view.offset(tuple(i))];
        auto center=i;
        center[d]=side<0?0:domain.bigEnd(d);
        const bool wall=gas_wall(external_port(lev,2*d+(side>0),center).kind);
        if(!wall) i[d]=side<0?0:domain.bigEnd(d);
        else i[d]=side<0?-1-i[d]:2*domain.length(d)-1-i[d];
        const auto q=traces[view.offset(tuple(i))];
        return wall?reflect_normal(q,d):q;
      };
      for(ax::BoxIterator it(ax::surroundingNodes(m.validbox(),d));it.ok();++it) {
        const auto& i=it();
        if(!own(i)) continue;
        const double aperture=plate?level.plate.open(i,d):1.;
        if(!aperture) {
          for(int k=0;k<columns;++k) dst(i,k)=0.;
          continue;
        }
        const int outer=g.isPeriodic(d)?0:i[d]==0?-1:i[d]==domain.length(d)?1:0;
        const auto* ls=grid.labels.data && outer>=0?grid.solid(view.offset(tuple(i-e))):nullptr;
        const auto* rs=grid.labels.data && outer<=0?grid.solid(view.offset(tuple(i))):nullptr;
        if((ls && rs) || (outer && (ls || rs))) {
          for(int k=0;k<=columns;++k) dst(i,k)=0.;
          continue;
        }
        const auto* embedded=ls?ls:rs;
        const int side=outer?outer:ls?-1:rs?1:0;
        const bool marked=replay && ((side>=0 && bad(i-e)) || (side<=0 && bad(i)));
        const auto wave=gas_wave(c,side!=0,marked);
        auto left=read(i-e),right=read(i);
        const unsigned boundary=2*d+(side>0);
        auto port=embedded?*embedded:outer?external_port(lev,boundary,side>0?i-e:i):
                  input.grid.ports[boundary];
        const bool wall=side && gas_wall(port.kind);
        // These physical fluxes were evaluated before the pressure gradient.
        // No diffusion is prescribed at an open plane. Use the very same
        // stage flux for the conservative update, restriction and diagnostics.
        if(resolved && outer && !wall) continue;
        if(outer && !orient_port(lev,boundary,side>0?i-e:i,port)) {failure=1;break;}
        auto origin=PortMaterial::interior;
        if(side) {
          const auto inside=side<0?right:left;
          left=right=inside;
          if((port.drive.size && side*component(inside.velocity,d)<inside.sound_speed &&
              !drive_port(gas.thermo(),clock.time_s,port)) ||
             !gas_boundary(gas,port,d,side,inside,left,right,&origin)) {failure=1;break;}
        }
        GasFlux flux{};
        flux.species={ns?scratch.data()+2*ns:nullptr,ns};
        if(input.amr.kapila && !stream_flux(view,i,d,wave,dst,flux)) {failure=1;break;}
        const bool complete=input.amr.kapila || (high && high_flux(lev,view,i,d,marked,flux));
        const auto base_l=left,base_r=right;
        const bool clipped=plate && !level.plate.regular(i,d);
        const bool reconstruct=!complete && !marked && !clipped && (!side || wall);
        bool slopes=false;
        GasTraces pair{base_l,base_r,0,true};
        HeatRange energy_range[2];
        bool limited=false;
        if(reconstruct) {
          // Both the first and second stencil points must stay on the
          // fluid side. A one-cell baffle may hide a different gas stream.
          const auto neighbour=[&](ax::IntVect center,ax::IntVect other) {
            if(grid.labels.data && (g.isPeriodic(d) || domain.contains(other)) &&
               grid.solid(view.offset(tuple(other)))) return reflect_normal(read(center),d);
            return read(other);
          };
          auto before=side<0 && grid.labels.data?reflect_normal(neighbour(i,i+e),d):
                      neighbour(i-e,i-e-e);
          auto after=side>0 && grid.labels.data?reflect_normal(before,d):neighbour(i,i+e);
          const GasFace line[]{before,base_l,base_r,after};
          const GasStencil stencil{{line,4},1,unsigned(d),g.CellSize(d),nullptr,c.limiter_length};
          pair=gas_traces(gas,stencil,{scratch.data(),ns},{ns?scratch.data()+ns:nullptr,ns});
          if(!side && (multi_material || !bounds.empty()) && !pair.first_order) {
            // A pure projection selects just one donor. With a Riemann
            // contribution both traces can transport material.
            const bool projection=input.amr.pressure && !input.amr.hybrid;
            const double speed=projection?level.projection.face[d].const_array(m)(i,LevelProjection::speed):0.;
            if(((!projection || speed>0.) &&
                !material_trace(view,i-e,d,1,pair.left,{scratch.data(),ns},energy_range[0])) ||
               ((!projection || speed<0.) &&
                !material_trace(view,i,d,-1,pair.right,{scratch.data()+ns,ns},energy_range[1]))) {
              pair={base_l,base_r,0,true};
              limited=true;
            } else limited=energy_range[0].flat || energy_range[1].flat;
          }
          left=pair.left;
          right=pair.right;
          slopes=!pair.first_order;
        }
        Status status{};
        const bool projected=input.amr.pressure && (!side || wall);
        const bool blend=input.amr.hybrid && !side;
        hybrid::Parts parts{};
        const auto blended_flux=[&]()->Status {
          const auto face=level.projection.face[d].const_array(m);
          const double speed=face(i,LevelProjection::speed);
          const double p=face(i,LevelProjection::traction);
          const double rho=speed>=0.?pair.left.density:pair.right.density;
          const hybrid::Trace trace{speed,p,rho};
          // HLLC and projection are two complete fluxes with one weight.
          // Neither traction nor pressure work is added again below.
          if(!marked && p>0. &&
             hybrid::flux(gas.thermo(),pair.left,pair.right,normal,trace,false,flux,parts) &&
             !parts.diffusive) return {};
          pair={base_l,base_r,0,true};
          slopes=false;
          limited=true;
          return hybrid::flux(gas.thermo(),base_l,base_r,normal,trace,true,flux,parts);
        };
        if(blend) status=blended_flux();
        else if(projected) {
          const auto face=level.projection.face[d].const_array(m);
          if(resolved)
            pressure_rates[d]=std::max(pressure_rates[d],
                                        std::abs(face(i,LevelProjection::speed))/g.CellSize(d));
          projected_flux(face,i,d,left,right,flux);
          if(input.amr.nested && !wall) {
            const auto store=[&](int offset,const GasFace& donor) {
              lag(i,offset)=donor.density;
              lag(i,offset+1)=donor.velocity.x;
              lag(i,offset+2)=donor.velocity.y;
              lag(i,offset+3)=donor.velocity.z;
              lag(i,offset+4)=donor.energy_density;
              for(int k=5;k<width;++k) lag(i,offset+k)=donor.fractions.data[k-5];
            };
            store(2,left);
            store(2+width,right);
          }
        }
        else if(wall && c.wall_flux!=GasWallFlux::mirror)
          status=wall_flux(c.wall_flux==GasWallFlux::thermal?&gas.thermo():nullptr,
                           side<0?right:left,d,side,flux,run.step.wall_tails);
        else if(!complete) status=gas_interface(gas,wave,normal,left,right,reconstruct,base_l,base_r,flux);
        if(!status) {failure=1;break;}
        SampleSlope adjusted{};
        if(input.amr.pdf.fields && !side && slopes && flux.fallback==GasFallback::none) {
          const bool send_l=blend?parts.left!=0.:flux.mass>0.;
          const bool send_r=blend?parts.right!=0.:flux.mass<0.;
          const auto data=state.const_array(m);
          double* first=pdf.increment.data();
          double* second=send_l?opposite.data():first;
          if((send_l && !pdf_trace(data,i-e,left,first,adjusted.left)) ||
             (send_r && !pdf_trace(data,i,right,second,adjusted.right))) {
            // A segregated ensemble can lack common capacity. Discard both
            // slopes, then rebuild gas, work, moment and sample donor weights.
            adjusted={};
            pair={base_l,base_r,0,true};
            slopes=false;
            if(blend) status=blended_flux();
            else if(projected) projected_flux(level.projection.face[d].const_array(m),i,d,base_l,base_r,flux);
            else status=gas_interface(gas,wave,normal,base_l,base_r,false,base_l,base_r,flux);
            if(!status) {failure=1;break;}
          }
        }
        if(input.amr.hybrid && !wall) {
          double speed=std::max(-flux.left_speed,flux.right_speed);
          if(blend) {
            if(parts.wave<1.) {
              const auto f=level.projection.face[d].const_array(m);
              speed=std::max(speed,std::abs(f(i,LevelProjection::speed))+
                                   std::max(pair.left.sound_speed,pair.right.sound_speed));
            }
            fan_weight=std::max(fan_weight,parts.wave);
            if(run.trace) {
              ++fan_counts[parts.diffusive?3:parts.wave==1.?2:parts.wave>0.?1:0];
              fan_counts[4]+=parts.left!=0. && parts.right!=0.;
            }
          }
          pressure_rates[d]=std::max(pressure_rates[d],speed/g.CellSize(d));
        }
        const bool fallback=flux.fallback!=GasFallback::none;
        const auto accepted=fallback?GasWave::hlle:wave;
        if(fallback) pair={base_l,base_r,0,true};
        if(input.amr.thermal_moment) {
          FaceWeights weights{};
          if(blend) {
            // The star velocity carries volume, while each mass-to-trace
            // density ratio carries the corresponding material image.
            const auto kind=parts.diffusive?GasWave::hlle:GasWave::hllc;
            const auto star=face_weights(pair.left,pair.right,d,kind,flux);
            const double u=level.projection.face[d].const_array(m)(i,LevelProjection::speed);
            const double up=(1.-parts.wave)*u;
            weights={parts.left/pair.left.density,parts.right/pair.right.density,
                     parts.wave*star.volume_left+std::max(up,0.),
                     parts.wave*star.volume_right+std::min(up,0.)};
          } else if(!wall && projected) {
            // One signed volume rate, no Riemann fan in a pressure projection.
            const double u=level.projection.face[d].const_array(m)(i,LevelProjection::speed);
            if(u>=0.) weights.mass_left=weights.volume_left=u;
            else weights.mass_right=weights.volume_right=u;
          } else if(!wall) weights=face_weights(pair.left,pair.right,d,accepted,flux);
          if(!thermal_flux(view,state.const_array(m),dst,i,d,side,wall,
                           weights,origin,pair,energy_range,flux)) {failure=1;break;}
        }
        if(face_pressure) dst(i,columns)=wall?component(flux.momentum,d):0.;
        if(auto* tr=grid.transport) {
          const auto l=side<0?i:i-e;
          const auto r=side>0?i-e:i;
          const auto li=view.offset(tuple(l)),ri=view.offset(tuple(r));
          // Only exposed faces enter the physical wall budget.
          // Fine faces supply the covered part of the boundary.
          const auto add=[&](){return tr->add(gas,grid,traces.data(),li,ri,d,side,flux,embedded);};
          if(outer && masked && !active(l)) {
            const auto saved=tr->stage;
            status=add();
            tr->stage=saved;
          } else status=add();
          if(!status) {failure=1;break;}
        }
        run.step.downgraded_faces+=clipped || limited || marked || flux.fallback!=GasFallback::none ||
                                   (input.amr.pdf.fields && reconstruct && !slopes);
        dst(i,0)=flux.mass;
        dst(i,1)=flux.momentum.x;
        dst(i,2)=flux.momentum.y;
        dst(i,3)=flux.momentum.z;
        dst(i,4)=flux.energy;
        for(int k=5;k<width;++k) dst(i,k)=flux.species.data[k-5];
        if(aperture<1.) for(int k=0;k<width;++k) dst(i,k)*=aperture;
        if(input.amr.pdf.fields) {
          const auto& tr=input.transport;
          const double mu=!side && tr.les()?
            .5*(tr.eddy[view.offset(tuple(i-e))]+tr.eddy[view.offset(tuple(i))]):0.;
          int ghost=0;
          if(mu>0. && lev && level.support.isDefined()) {
            const auto support=level.support.const_array(m);
            if(!support(i)) ghost=1;
            else if(!support(i-e)) ghost=-1;
            if(ghost) pdf_offset(state.const_array(m),level.parents.const_array(m),
                                 ghost>0?i-e:i,ghost>0?i:i-e);
          }
          // HLLE can exchange both materials even at zero net mass.
          // The marked and failed-star fluxes use cell donors and no
          // trace increment. Prescribed supply carries no deviations.
          const auto mass=blend?SampleMass{parts.left,parts.right}:
                          wall?SampleMass{}:sample_mass(pair,d,side,accepted,origin,flux);
          pdf_flux(state.const_array(m),dst,i,d,mass,mu/g.CellSize(d),adjusted,ghost);
        }
      }
    }
    if(auto* tr=grid.transport) {
      auto& batch=trial[lev];
      batch.enthalpy=std::max(batch.enthalpy,tr->stage.enthalpy_flux);
      batch.defect=std::max(batch.defect,tr->stage.mass_defect);
      for(int side=0;side<6;++side) {
        batch.heat+=tr->stage.walls[side*5+3];
        batch.work+=tr->stage.walls[side*5+4];
      }
    }
  }
  flux_seconds+=MPI_Wtime()-start;
  const auto t=MPI_Wtime();
  if(input.amr.pressure) {
    if(resolved && opening_wave>0.) peak=std::max(peak,opening_wave+limits[lev].diffusivity);
    double check[]{peak,double(failure),limits[lev].advection_diffusion,
                   pressure_rates[0],pressure_rates[1],pressure_rates[2],
                   std::max(pressure_rates[3],limits[lev].diffusivity),fan_weight};
    ax::ParallelDescriptor::ReduceRealMax(check,input.amr.hybrid?8:check_faces?7:2);
    if(input.amr.hybrid) fan_weight=check[7];
    run.step.peak_cfl=std::max(run.step.peak_cfl,clock.dt*check[0]);
    failure=check[1]!=0. || !window.wave_ok(run.step.peak_cfl);
    if(check_faces) {
      // Directional maxima across both levels bound mixed coarse/fine
      // stencils, including normal velocity from the pressure correction.
      double actual{};
      for(int k=0;k<4;++k) actual+=(pressure_rates[k]=check[3+k]);
      pressure_cfl=std::max(pressure_cfl,clock.dt*std::max(actual,check[2]));
      if(!(pressure_cfl<=1.)) failure=1;
    }
  } else ax::ParallelDescriptor::ReduceIntMax(failure);
  reduction(t);
  if(!failure) for(int d=0;d<3;++d) if(domain.length(d)>1)
    level.flux[d].OverrideSync(*level.owner[d],g.periodicity());
  communication+=MPI_Wtime()-t;
  return !failure;
}

bool GasHierarchy::update(int lev,unsigned s,GasStage clock,bool& blocked) {
  auto& level=levels[lev];
  const auto& g=Geom(lev);
  const std::size_t ns=width-5;
  int failed{};
  for(ax::MFIter m(level.state);m.isValid();++m) {
    const auto state=level.stage(0).const_array(m);
    const auto current=level.stage(s).const_array(m);
    const auto dst=level.work[s%2].array(m);
    const auto bad=level.bad.array(m);
    const bool plate=input.amr.orifice.last!=0;
    const GasDuct duct{input.areas.empty()?nullptr:input.areas.data(),g.CellSize(0)};
    const auto force=(plate || duct.area)?level.force.const_array(m):ax::Array4<const double>{};
    const bool covered=stage_fluxes() && lev<finestLevel();
    const auto leaf_cell=covered?leaf.const_array(m):ax::Array4<const int>{};
    const auto beta=input.amr.kapila?level.expansion.const_array(m):ax::Array4<const double>{};
    const auto view=block_view(m.validbox(),m.fabbox(),g);
    const auto thermal=input.amr.thermal_moment?level.thermal.const_array(m):ax::Array4<const double>{};
    ax::Array4<const double> f[3];
    for(int d=0;d<3;++d) f[d]=level.flux[d].const_array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto& i=it();
      // These parents receive the fine stage average before any reuse.
      if(covered && !leaf_cell(i)) continue;
      const double fraction=plate?level.plate.section(i).fraction():
          !input.fluid_marker.empty() && solid(lev,i)?0.:1.;
      if(!fraction) {
        for(int k=0;k<columns;++k) dst(i,k)=state(i,k);
        continue;
      }
      const double inv=1./(duct.area?duct.volume(i[0]):view.volume()*fraction);
      double divergence{};
      if(input.amr.kapila) {
        // Sum the accepted phase volume fluxes to obtain face velocity.
        for(int d=0;d<3;++d) if(g.Domain().length(d)>1) {
          const auto e=ax::IntVect::TheDimensionVector(d);
          const auto speed=[&](ax::IntVect j) {
            return f[d](j,width+2)+f[d](j,width+3);
          };
          divergence+=(speed(i+e)-speed(i))/g.CellSize(d);
        }
      }
      const auto flux_rate=[&](int k) {
        double rate{};
        for(int d=0;d<3;++d) if(g.Domain().length(d)>1) {
          const auto e=ax::IntVect::TheDimensionVector(d);
          const double low=duct.area?duct.area[i[0]]:view.area(d);
          const double high=duct.area?duct.area[i[0]+1]:low;
          rate+=inv*(low*f[d](i,k));
          rate-=inv*(high*f[d](i+e,k));
        }
        return rate;
      };
      const int remap=remap_begin();
      for(int k=int(input.amr.thermal_moment);k<columns;++k) {
        if(input.amr.thermal_moment && k==width) continue;
        if(input.amr.kapila && (!k || (k>=5 && k<width))) continue;
        double rate=flux_rate(k);
        if(plate && k>=1 && k<=3) rate+=inv*force(i,k-1);
        if(duct.area && k==1) rate+=force(i)/duct.volume(i[0]);
        if(input.amr.kapila && k>=width+2) rate+=beta(i,k-width-2)*divergence;
        dst(i,k)=clock.value(state(i,k),current(i,k),rate);
      }
      if(input.amr.kapila) stream_totals(dst,i);
      bool remapped=true;
      double last{};
      if(input.amr.thermal_moment) {
        // Form the advective image with the same SSP weights as E and
        // rho*Y. Physical diffusion, pressure work and heat stay in dst.
        // Sum the conservative partial-density equations, including
        // the dependent species. Computing a separate mass update can
        // accumulate several ulps of false deficit when it is absent.
        // Diffusive species fluxes have zero sum and stay out of rho.
        point::FractionSum total{};
        for(int k=5;k<width;++k) {
          const double mass=input.grid.transport?
            clock.value(state(i,k),current(i,k),flux_rate(remap+thermal_flux_slots+k-5)):dst(i,k);
          scratch[k-5]=mass;
          total.add(mass);
        }
        last=clock.value(thermal(i,start_last),thermal(i,current_last),flux_rate(remap+carried_last));
        total.add(last);
        const double rho=dst(i,0)=total.value();
        if(rho>0.) for(std::size_t k=0;k<ns;++k) scratch[k]/=rho;
        const double energy=clock.value(internal_density(state,i),internal_density(current,i),
                                        flux_rate(remap+carried_internal));
        const double pi=clock.value(thermal(i,start_pressure),thermal(i,current_pressure),
                                    flux_rate(remap+carried_pressure));
        double mixed{};
        remapped=last>=0. && thermal_difference(rho,{scratch.data(),ns},pi,energy,mixed);
        const double passive=clock.value(state(i,width),current(i,width),flux_rate(remap+carried_extra));
        ThermalJump jump;
        for(int d=0;d<3;++d) if(g.Domain().length(d)>1) {
          const auto j=i+ax::IntVect::TheDimensionVector(d);
          const double area=view.area(d);
          jump.material+=area*(f[d](i,remap+material_jump)+f[d](j,remap+material_jump));
          jump.pressure+=area*(f[d](i,remap+pressure_jump)+f[d](j,remap+pressure_jump));
        }
        dst(i,width)=ThermalJump::blend(jump.share(),passive,mixed);
      }
      GasRecovery q{};
      if(ns) q.primitive.fractions={scratch.data()+ns,ns};
      GasFace face{};
      StreamState phase{};
      const bool valid=input.amr.kapila?stream_state(dst,i,{scratch.data(),ns},face,phase):
                       remapped && bool(input.gas.recover(
                         cell(dst,i,{scratch.data(),ns},input.amr.thermal_moment),q));
      if(!valid) {
        if(run.trace && input.amr.thermal_moment && !failed) {
          std::fprintf(stderr,"GAS thermal_reject t=%.17g s=%u l=%d at=%d,%d,%d replay=%d start=%.17g "
                              "current=%.17g rate=%.17g last=%.17g moment=%d",
                       clock.time_s,s,lev,i[0],i[1],i[2],bad(i),thermal(i,start_last),
                       thermal(i,current_last),flux_rate(remap+carried_last),last,int(remapped));
          // A rejected remap has not written the extra state yet.
          for(int k=0;k<width+int(remapped);++k) std::fprintf(stderr," %.17g",dst(i,k));
          std::fprintf(stderr,"\n");
        }
        if(run.trace && input.amr.kapila && !failed) {
          std::fprintf(stderr,"GAS stream_reject t=%.17g s=%u at=%d,%d,%d r=%d",clock.time_s,s,
                       i[0],i[1],i[2],bad(i));
          for(int k=0;k<columns;++k) std::fprintf(stderr," %.17g",dst(i,k));
          std::fprintf(stderr,"\n");
        }
        failed=std::max(failed,bad(i)?2:1);
        bad(i)=1;
        ++run.step.failed_cells;
      }
    }
  }
  const auto t=MPI_Wtime();
  ax::ParallelDescriptor::ReduceIntMax(failed);
  reduction(t);
  blocked=failed==2;
  return failed==0;
}

// Signed kg/s through the origin of a one-dimensional periodic domain.
// When only one side is refined, reflux uses that side's fine flux. The
// two copies of a same-level periodic face have already been synchronized.
double GasHierarchy::periodic_rate(int axis) const {
  for(int lev=finestLevel();lev>=0;--lev) {
    const auto& g=Geom(lev);
    const auto& box=g.Domain();
    auto plane=box.smallEnd();
    if(!boxArray(lev).contains(plane)) {
      if(!boxArray(lev).contains(box.bigEnd())) continue;
      plane[axis]=box.bigEnd(axis)+1;
    }
    const auto& flux=levels[lev].flux[axis];
    for(ax::MFIter m(flux);m.isValid();++m) if(m.validbox().contains(plane))
      return block_view(box,box,g).area(axis)*flux.const_array(m)(plane,0);
    break;
  }
  return 0.;
}

void GasHierarchy::integrate(int lev,GasStage clock) {
  if(input.amr.orifice.last) plate_integral(lev,clock);
  if(!input.fluid_marker.empty()) wall_balance(lev,clock);
  if(!input.areas.empty())
    run.step.wall_impulse_x+=clock.integral_s()*levels[lev].force.sum(0,true);
  if(input.grid.transport) transport[lev].add(trial[lev],clock.integral_s());
  if(input.control.scheme==GasScheme::teno) counts[lev].add(pass_counts[lev]);
  auto& level=levels[lev];
  const auto& g=Geom(lev);
  for(int d=0;d<3;++d) {
    if(g.Domain().length(d)==1 || g.isPeriodic(d)) continue;
    const auto& f=level.flux[d];
    for(ax::MFIter m(f);m.isValid();++m) {
      const auto view=block_view(m.validbox(),m.fabbox(),g);
      const auto a=f.const_array(m);
      for(int side:{-1,1}) {
        const int j=side<0?0:g.Domain().length(d);
        if(j<m.validbox().smallEnd(d) || j>m.validbox().bigEnd(d)) continue;
        auto plane=m.validbox();
        plane.setSmall(d,j);
        plane.setBig(d,j);
        const double area=input.areas.empty()?view.area(d):input.areas[j];
        const double scale=-side*clock.integral_s()*area;
        const auto active=lev<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
        for(ax::BoxIterator it(plane);it.ok();++it) {
          auto i=it();
          if(side>0) --i[d];
          if(lev<finestLevel() && !active(i)) continue;
          if(face_pressure) {
            if(solid(lev,i)) continue;
            const unsigned dir=2*d+(side>0);
            surface(dir,side,clock.integral_s()*area,a,it(),gas_wall(external_port(lev,dir,i).kind));
          }
          if(!run.step.ports.empty()) {
            const unsigned dir=2*d+(side>0);
            const auto patch=external_port(lev,dir,i).patch_id;
            const double weight=clock.quadrature*area;
            if(patch && !torque.empty())
              angular_rate(lev,dir,i,patch,{-side*weight*a(it(),1),-side*weight*a(it(),2),
                                             -side*weight*a(it(),3)});
            const auto port=patch?5+patch:dir;
            run.step.ports[port].add(weight,-side*weight*a(it(),0));
            auto* row=run.step.port_exchange.row(port);
            for(int k=0;k<width;++k) row[k]-=side*weight*a(it(),k);
          }
          for(int k=0;k<width;++k) run.step.boundary_change[k]+=scale*a(it(),k);
        }
      }
    }
  }
}

}  // namespace hundun::detail
