// SPDX-License-Identifier: Apache-2.0
#include "supersonic_sweep_detail.hpp"
#include "mpi_supersonic_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_transport_detail.hpp"

#include <algorithm>
#include <chrono>

namespace hundun::detail {
namespace {
using Clock=std::chrono::steady_clock;
constexpr Real3 normals[]{{1,0,0}, {0,1,0}, {0,0,1}};

}  // namespace

std::size_t GasSweep::Line::at(int pos) const noexcept {
  if(pos<0 && lower) return exchange->ghost(2*axis,row,unsigned(-pos-1));
  if(pos>=count && upper) return exchange->ghost(2*axis+1,row,unsigned(pos-count));
  if(periodic) pos=pos<0?pos+count:pos>=count?pos-count:pos;
  return first+stride*std::size_t(std::clamp(pos,0,count-1));
}

bool GasSweep::Line::full(int pos) const noexcept {
  if(!periodic && ((!lower && pos<2) || (!upper && pos+3>=count))) return false;
  if(labels)
    for(int j=pos-2;j<=pos+3;++j) if(labels[at(j)]) return false;
  return true;
}

GasSweep::Line GasSweep::line_at(unsigned d,std::size_t row) const noexcept {
  const auto n=grid.cells;
  const auto count=d==0?n.x:d==1?n.y:n.z;
  const auto stride=MeshBlock{{},n,{},n,{},grid.spacing}.stride(d);
  const auto first=(row/stride)*stride*count+row%stride;
  const auto* exchange=grid.exchange;
  const bool lo=exchange && exchange->peer(2*d);
  const bool hi=exchange && exchange->peer(2*d+1);
  const bool wrap=grid.boundary[d]==GasBoundary::periodic && !lo && !hi;
  return {d,count,first,stride,row,wrap,lo,hi,exchange,grid.labels.data};
}

Status GasSweep::face(const Line& line,int pos,int side,const GasPort* solid) noexcept {
  const unsigned d=line.axis;
  const auto l=line.at(pos), r=side?l:line.at(pos+1);
  const double dx=component(grid.size(l),d);
  const bool mapped=grid.columns.data && d==1;
  const GasFrame frame(mapped?grid.slope(l,side>=0):0.);
  const auto left = frame.trace(cells[l]);
  const auto right = frame.trace(cells[r]);
  const bool downgrade = replay && (troubled[l] || troubled[r]);
  const auto wave=gas_wave(control,side!=0,downgrade);
  auto ql = left, qr = right;
  const auto& port=solid?*solid:side?grid.port(2*d+(side>0),l):grid.ports[2*d];
  if(side) {
    auto boundary_port=port;
    if(port.drive.size && side*component(left.velocity,d)<left.sound_speed) {
      const auto sampled=drive_port(gas.thermo(),time_s,boundary_port);
      if(!sampled) return sampled;
    }
    if(frame.s) boundary_port.reference=frame.trace(boundary_port.reference);
    const auto status=gas_boundary(gas,boundary_port,d,side,left,ql,qr);
    if(!status && fixed_static(boundary_port) && status.code==StatusCode::numerical_failure)
      return {StatusCode::rejected_step,status.detail};
    if(!status) return status;
  }
  auto stamp = control.profile ? Clock::now() : Clock::time_point{};
  const bool high=control.scheme==GasScheme::teno;
  const bool reconstruct=control.scheme==GasScheme::muscl || control.scheme==GasScheme::sharp || high;
  bool complete=false;
  if(high) {
    auto& record=report.stencil;
    auto mark=[&](std::uint64_t& count,GasIncident& first) {
      if(!count++) first={stage,l,d,side<0?0U:1U};
    };
    if(downgrade) mark(record.replay,record.first_replay);
    else if(side || !line.full(pos)) mark(record.edge,record.first_edge);
    else {
      const GasFace q[]{cells[line.at(pos-2)],cells[line.at(pos-1)],left,right,
                        cells[line.at(pos+2)],cells[line.at(pos+3)]};
      const double* adjust=quadrature?quadrature+l*(5+flux.species.size):nullptr;
      if(adjust && !adjust[0]) adjust=nullptr;
      const auto choice=teno_flux(gas,{{q,6},2,d,dx},stencil_work,flux,adjust);
      complete=choice==TenoChoice::smooth || choice==TenoChoice::selected;
      if(complete && adjust) ++record.integrated;
      if(choice==TenoChoice::compression) mark(record.compression,record.first_compression);
      else if(choice==TenoChoice::material) mark(record.material,record.first_material);
      else if(choice==TenoChoice::outflow) mark(record.outflow,record.first_outflow);
      else if(!complete) mark(record.invalid,record.first_invalid);
      else if(choice==TenoChoice::smooth) ++record.smooth;
      else ++record.selected;
    }
    if(!side && line.upper && pos==line.count-1) {
      ++record.shared;
      if(!complete) ++record.shared_lower;
    }
  }
  if(initial && !side && !downgrade) {
    if(line.full(pos)) {
      const GasFace q[]{initial[line.at(pos-2)],initial[line.at(pos-1)],initial[l],
                        initial[r],initial[line.at(pos+2)],initial[line.at(pos+3)]};
      double p{};
      complete=detail::sweep_contact({{q,6},2,d,dx},dt,flux,p);
      if(complete) {
        report.contact_pressure_low_pa=report.contact_faces?
            std::min(report.contact_pressure_low_pa,p):p;
        report.contact_pressure_high_pa=std::max(report.contact_pressure_high_pa,p);
        ++report.contact_faces;
      }
    }
  }
  const bool trace=reconstruct && !complete && !downgrade && (!side || gas_wall(port.kind));
  const auto base_l=ql,base_r=qr;
  if (trace) {
    // A reflecting plane has the same inviscid stencil as a mirrored
    // domain. Mirror the slopes on the adjacent internal face as well.
    auto neighbor=[&](int centre,int dir) {
      const int i=centre+dir;
      const auto j=line.at(i);
      const auto* boundary=grid.solid(j,2*d+(dir>0));
      // As for an open outer face, extend the adjacent fluid average into
      // the slope stencil. Never reflect velocity or read a masked value.
      if(boundary && !gas_wall(boundary->kind)) return frame.trace(cells[line.at(centre)]);
      if(boundary || (!line.periodic &&
         ((i<0 && !line.lower && gas_wall(grid.port(2*d,line.at(centre)).kind)) ||
          (i>=line.count && !line.upper && gas_wall(grid.port(2*d+1,line.at(centre)).kind))))) {
        auto q=cells[line.at(centre)];
        if(!mapped) return reflect_normal(q,d);
        // The plane used for the stencil reflection can differ from the
        // current face, including a solid on the far side of an MPI cut.
        const GasFrame wall(grid.slope(l,unsigned(centre-pos+(dir>0))));
        auto v=wall.local(q.velocity);
        v.y=-v.y;
        q.velocity=wall.world(v);
        return frame.trace(q);
      }
      return frame.trace(cells[j]);
    };
    // Build the far trace of a reflecting boundary by symmetry. Never read
    // through a thin obstruction, even if it is only a single cell wide.
    const auto before=side<0?reflect_normal(neighbor(pos,1),d):neighbor(pos,-1);
    const auto after=side>0?reflect_normal(before,d):neighbor(pos+(side==0),1);
    const GasFace q[]{before,base_l,base_r,after};
    double spacing[4]{};
    if(grid.widths.data) {
      const auto extent=[&](int offset,std::size_t cell) {
        const auto i=line.at(offset);
        return component(grid.size(grid.solid(i)?cell:i),d);
      };
      spacing[1]=dx;
      spacing[2]=component(grid.size(r),d);
      spacing[0]=extent(pos+(side<0?1:-1),l);
      spacing[3]=side?spacing[0]:extent(pos+2,r);
    }
    const detail::GasStencil stencil{{q,4},1,d,dx,grid.widths.data?spacing:nullptr,
                                      control.limiter_length};
    const auto pair=gas_traces(gas,stencil,yl,yr);
    ql=pair.left;
    qr=pair.right;
    report.slope_cuts+=pair.cuts;
    report.first_order_faces+=pair.first_order;
  }
  if (control.profile) {
    const auto now = Clock::now();
    report.reconstruction_seconds += std::chrono::duration<double>(now - stamp).count();
    stamp = now;
  }
  Status status{};
  if(side && gas_wall(port.kind) && control.wall_flux!=GasWallFlux::mirror) {
    const auto* model=control.wall_flux==GasWallFlux::thermal?&gas.thermo():nullptr;
    status=wall_flux(model,side<0?qr:ql,d,side,flux,wall_tails);
    if(!status) return status;
  } else if(!complete) {
    status=gas_interface(gas,wave,normals[d],ql,qr,trace,base_l,base_r,flux);
  }
  const auto reason = flux.fallback;
  reduced=reason!=GasFallback::none || downgrade;
  if (reduced) {
    ++report.downgraded_faces;
    if (!report.first_face.stage)
      report.first_face = {stage, l, d, downgrade ? 4U : static_cast<unsigned>(reason)};
    report.wave_failures += reason == GasFallback::wave;
    report.pressure_failures += reason == GasFallback::pressure;
    report.energy_failures += reason == GasFallback::energy;
  }
  if (control.profile)
    report.flux_seconds += std::chrono::duration<double>(Clock::now()-stamp).count();
  if (!status) return status;
  if(side && grid.surface_budget) face_pressure=component(flux.momentum,d);
  if(frame.s) flux.momentum=frame.world(flux.momentum);
  return grid.transport?grid.transport->add(gas,grid,cells,l,r,d,side,flux,solid):Status{};
}

Status GasSweep::surface(const Line& line,int pos,int side,double area,const GasPort* solid) noexcept {
  const auto status=face(line,pos,side,solid);
  if(!status) return status;
  collect(line.at(pos),-side,area);
  accumulate_flux(boundary,-side*area,flux);
  if(ports.size && (!solid || solid->patch_id)) {
    const unsigned dir=2*line.axis+(side>0);
    const auto patch=solid?solid->patch_id:grid.port(dir,line.at(pos)).patch_id;
    if(ports.size<6 || patch>ports.size-6)
      return {StatusCode::invalid_plan,881U};
    const auto port=patch?5+patch:dir;
    ports.data[port].add(area,-side*area*flux.mass);
    // The same post-limiter, world-frame, viscous flux as collect().
    // Redo this table on every lower-order retry of the current stage.
    if(port_exchange) accumulate_flux(port_exchange->row(port),-side*area,flux);
  }
  if(grid.surface_budget) {
    const unsigned dir=2*line.axis+(side>0);
    const bool wall=gas_wall(solid?solid->kind:grid.port(dir,line.at(pos)).kind);
    const unsigned group=solid?(wall?1U:2U):0U;
    auto* v=surfaces.data()+8*(6*group+dir);
    v[0]+=area;
    if(wall) {
      v[1]+=area*face_pressure;
      v[7]+=area;
    }
    v[2]-=side*area*flux.mass;
    v[3]-=side*area*flux.momentum.x;
    v[4]-=side*area*flux.momentum.y;
    v[5]-=side*area*flux.momentum.z;
    v[6]-=side*area*flux.energy;
    if(!solid && grid.wall_profiles[dir]) {
      auto& q=(*profiles)[dir][line.row];
      const auto u=grid.port(dir,line.at(pos)).wall_velocity;
      auto normal=normals[line.axis];
      if(grid.columns.data && line.axis==1)
        normal=GasFrame(grid.slope(line.at(pos),side>0)).world(normal);
      q[0]=face_pressure;
      q[5]=0.;
      for(unsigned k=0;k<3;++k) {
        q[k+1]=-side*(component(flux.momentum,k)-component(normal,k)*face_pressure);
        q[5]+=q[k+1]*component(u,k);
      }
      q[4]=-side*flux.energy-q[5];
    }
  }
  return {};
}

void GasSweep::collect(std::size_t cell,double sign,double area) noexcept {
  auto* to=rates+cell*(5+flux.species.size);
  const double scale=sign/gas_volume(grid,cell);
  to[0]+=scale*(area*flux.mass);
  to[1]+=scale*(area*flux.momentum.x);
  to[2]+=scale*(area*flux.momentum.y);
  to[3]+=scale*(area*flux.momentum.z);
  to[4]+=scale*(area*flux.energy);
  for(std::size_t k=0;k<flux.species.size;++k) to[5+k]+=scale*(area*flux.species.data[k]);
}

Status GasSweep::run() noexcept {
  if(grid.transport && grid.transport->before_cfl()) {
    // Derivatives were evaluated before the CFL check. The replay
    // starts with identical states but a different face order.
    grid.transport->stage={};
  } else if(grid.transport) {
    const auto ready=grid.transport->prepare(grid,cells,stage);
    if(!ready) return ready;
  }
  // Each sweep contributes one wall sample, including ordinary transport
  // with gradients prepared here and any replay after local fallback.
  if(grid.transport) {
    auto& heat=grid.transport->stage_heat_w;
    std::fill(heat.begin(),heat.end(),0.);
  }
  const auto patch=grid.cells;
  const int dims[]{patch.x,patch.y,patch.z};
  const std::size_t n=std::size_t(patch.x)*patch.y*patch.z;
  const std::size_t width=5+flux.species.size, packet=width+1;
  const auto* a=grid.area_m2.data;
  const auto* exchange=grid.exchange;
  Status status;
  wall_force=0.;
  wall_tails=0;
  if(grid.surface_budget) surfaces.fill(0.);
  if(ports.size) std::fill_n(ports.data,ports.size,PortFlow{});
  if(port_exchange) port_exchange->clear();
  for(unsigned d=0;d<3;++d) {
    const auto count=dims[d];
    if(count==1) continue;
    if(quadrature) {
      const auto stamp=control.profile?Clock::now():Clock::time_point{};
      const auto integrated=integrate_faces(d);
      if(!integrated) return integrated;
      if(control.profile)
        report.reconstruction_seconds+=std::chrono::duration<double>(Clock::now()-stamp).count();
    }
    const auto base=line_at(d,0);
    const bool lo=base.lower,hi=base.upper,wrap=base.periodic;
    const auto rows=n/count;
    const double uniform=gas_area(grid,0,d);
    // The last cell in a line owns its positive cut (or periodic seam).
    // Send its area-integrated flux and order decision to the first cell
    // of the next line. Even on failure, finish every scheduled transfer.
    if(hi || wrap) {
      std::fill_n(outgoing,packet*rows,0.);
      for(std::size_t j=0;j<rows && status;++j) {
        const auto line=line_at(d,j);
        if(grid.labels.data && (grid.solid(line.at(count-1)) || grid.solid(line.at(count)))) continue;
        status=face(line,count-1,0);
        if(!status) break;
        auto* data=outgoing+packet*j;
        const double area=grid.columns.data?channel_area(grid,line.at(count-1),d,1):
                          a?a[count]:grid.widths.data?gas_area(grid,line.first,d):uniform;
        accumulate_flux(data,area,flux);
        data[width]=reduced;
        if(hi) ++report.shared_faces;
      }
    }
    if(lo || hi) {
      const auto sent=exchange->transfer(d,packet*rows,outgoing,incoming);
      if(!sent) status=sent;
    }
    for(std::size_t j=0;j<rows && status;++j) {
      const auto line=line_at(d,j);
      const double cross=grid.widths.data?gas_area(grid,line.first,d):uniform;
      auto area=[&](int i) {
        if(grid.columns.data) return channel_area(grid,line.at(i?i-1:0),d,i>0);
        return a?a[i]:cross;
      };
      auto apply=[&](int pos,int side,const double* data) {
        const auto cell=line.at(pos);
        double* to=rates+cell*width;
        const auto scale=-side/gas_volume(grid,cell);
        for(std::size_t k=0;k<width;++k) to[k]+=scale*data[k];
      };
      // Only a gas-gas interface uses a shared flux. A gas-solid interface
      // belongs to the gas rank regardless of the sign of its normal.
      if(!grid.solid(line.first)) {
        const auto* wall=lo || wrap?grid.solid(line.at(-1),2*d):nullptr;
        if((lo || wrap) && !wall) {
          const auto* data=(lo?incoming:outgoing)+packet*j;
          apply(0,-1,data);
          if(lo) report.shared_downgrades+=data[width]!=0.;
        } else {
          status=surface(line,0,-1,area(0),wall);
          if(!status) break;
        }
      }
      for(int pos=0;pos<count-1;++pos) {
        if(grid.labels.data) {
          const auto* left=grid.solid(line.at(pos),2*d);
          const auto* right=grid.solid(line.at(pos+1),2*d+1);
          if(left || right) {
            if(!left) status=surface(line,pos,1,area(pos+1),right);
            if(!right) status=surface(line,pos+1,-1,area(pos+1),left);
            if(!status) break;
            continue;
          }
        }
        status=face(line,pos,0);
        if(!status) break;
        const double size=area(pos+1);
        collect(line.at(pos),-1.,size);
        collect(line.at(pos+1),1.,size);
      }
      if(!status) break;
      if(!grid.solid(line.at(count-1))) {
        const auto* wall=hi || wrap?grid.solid(line.at(count),2*d+1):nullptr;
        if((hi || wrap) && !wall) apply(count-1,1,outgoing+packet*j);
        else status=surface(line,count-1,1,area(count),wall);
      }
    }
  }
  if(a && status) {
    for(std::size_t i=0;i<n;++i) {
      const double force=cells[i].pressure_pa*(a[i+1]-a[i]);
      rates[i*width+1]+=force/gas_volume(grid,i);
      wall_force+=force;
    }
  }
  return exchange?exchange->agree(status):status;
}
}  // namespace hundun::detail
