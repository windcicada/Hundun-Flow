// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
using P=LevelProjection;
using Index=ax::IntVect;
} // namespace

// Retain the actual, limited states. For a trace species the cell
// value can be orders of magnitude larger than its outgoing trace.
// Slots 0 and 1 hold the current traction and speed. Each side holds
// density, velocity, total energy density and independent mass fractions.
void GasHierarchy::store_faces(int l) {
  auto& p=levels[l].projection;
  // MUSCL needs a second axial neighbour. Only the full pass needs
  // these four EOS values. Leave the Krylov halos one cell wide.
  // Work[1] is unused during the nested single-temperature projection.
  if(input.control.scheme==GasScheme::muscl && halo>=2) {
    const auto start=MPI_Wtime();
    auto& outer=levels[l].work[1];
    static_assert(P::temperature==P::eos+1 && P::gamma==P::eos+2);
    ax::MultiFab::Copy(outer,p.field,P::eos,0,3,0);
    ax::MultiFab::Copy(outer,p.field,P::sound,3,1,0);
    // Reset the temperature flag on all ghosts before filling just
    // this rank's axial neighbours. Remote copies use the normal EOS.
    outer.setBndry(0.,1,1);
    const auto& local=outer.getFB(outer.nGrowVect(),Geom(l).periodicity(),true);
    outer.FB_local_copy_cpu(local,0,4);
    communication+=MPI_Wtime()-start;
  }
  for(int d=0;d<3;++d) if(Geom(l).Domain().length(d)>1) {
    auto& old=p.previous[d];
    const auto& face=p.face[d];
    if(!old.isDefined()) old.define(face.boxArray(),face.DistributionMap(),2+2*width,0);
    static_assert(P::traction==0 && P::speed==1);
    ax::MultiFab::Copy(old,face,0,0,2,0);
  }
}

// An inner sweep only updates the pressure-sensitive part of a face
// flux. A reversal selects the opposite trace of the same full pass.
// The cell update still starts from the fixed stage
// base. A complete assembly replaces these fluxes before acceptance.
bool GasHierarchy::correct_faces(double dt,double diffusion) {
  pressure_rates[3]=diffusion;
  for(int l=0;l<=finestLevel();++l) {
    const auto start=MPI_Wtime();
    auto& level=levels[l];
    const auto& g=Geom(l);
    const auto& state=level.stage(1);
    for(int d=0;d<3;++d) {
      const int n=g.Domain().length(d);
      if(n==1) continue;
      const auto e=Index::TheDimensionVector(d);
      auto& flux=level.flux[d];
      for(ax::MFIter m(state);m.isValid();++m) {
        const auto p=level.projection.face[d].const_array(m);
        const auto f=flux.array(m);
        const auto lag=level.projection.previous[d].array(m);
        const auto own=level.owner[d]->const_array(m);
        for(ax::BoxIterator it(ax::surroundingNodes(m.validbox(),d));it.ok();++it) {
          const auto& j=it();
          if(!own(j)) continue;
          const auto i=j-e;
          if(!g.isPeriodic(d) && (j[d]==0 || j[d]==n)) {
            // pressure_opening already rebuilt the complete boundary
            // flux with the current impulse and the actual exterior.
            const auto cell=j[d]?i:j;
            const unsigned side=2*d+int(j[d]!=0);
            if(solid(l,cell) || !gas_wall(external_port(l,side,cell).kind)) continue;
          }
          const double face=p(j,P::traction),old=lag(j,P::traction);
          lag(j,P::traction)=face;
          if(!p(j,P::tau)) {
            // No pressure work at a stationary wall.
            if(face>0.) f(j,1+d)+=face-old;
            continue;
          }
          const double v=p(j,P::speed),prior=lag(j,P::speed);
          lag(j,P::speed)=v;
          pressure_rates[d]=std::max(pressure_rates[d],std::abs(v)/g.CellSize(d));
          const int a=prior>=0.?2:2+width,b=v>=0.?2:2+width;
          const double m0=prior*lag(j,a),m=v*lag(j,b);
          // Remove the previous inviscid part in the original operation
          // order. Keep the stress, heat and species diffusion unchanged.
          f(j,0)=m;
          for(int k=0;k<3;++k) {
            const double old_force=m0*lag(j,a+1+k)+(d==k?old:0.);
            f(j,1+k)=(f(j,1+k)-old_force)+(m*lag(j,b+1+k)+(d==k?face:0.));
          }
          f(j,4)=(f(j,4)-prior*(lag(j,a+4)+old))+v*(lag(j,b+4)+face);
          for(int k=5;k<width;++k)
            f(j,k)=(f(j,k)-m0*lag(j,a+k))+m*lag(j,b+k);
        }
      }
    }
    const auto t=MPI_Wtime();
    flux_seconds+=t-start;
    for(int d=0;d<3;++d) if(g.Domain().length(d)>1)
      level.flux[d].OverrideSync(*level.owner[d],g.periodicity());
    communication+=MPI_Wtime()-t;
  }
  // The material rate comes from the same full flux. Check updated
  // face velocities and open waves now, then validate the cell EOS and
  // both complete rate bounds again with the next full evaluation.
  const auto t=MPI_Wtime();
  double guard[]{pressure_rates[0],pressure_rates[1],pressure_rates[2],opening_wave};
  ax::ParallelDescriptor::ReduceRealMax(guard,4);
  reduction(t);
  pressure_cfl=std::max(pressure_cfl,dt*(guard[0]+guard[1]+guard[2]+diffusion));
  auto& peak=run.step.peak_cfl;
  peak=std::max(peak,dt*(guard[3]+diffusion));
  return pressure_cfl<=1. && input.pressure_window().wave_ok(peak);
}

} // namespace hundun::detail
