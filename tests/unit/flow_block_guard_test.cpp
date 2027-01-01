// SPDX-License-Identifier: Apache-2.0
#include "flow_block_guard_detail.hpp"
#include "flow_block_interval_detail.hpp"
#include "../support/piso_fixture.hpp"

#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun;
using namespace hundun::detail;

void check(bool ok,const char* where) {
  if(!ok) {
    std::fprintf(stderr,"failed: %s\n",where);
    std::exit(1);
  }
}

void segments() {
  using G=IntervalGuard;
  using O=OpeningStep;
  const PressureWindow window{0.,false,true};
  const BlockRates rate{4.,1.,4.,0.,imex::unclassified};
  O step;
  step.peak[O::trigger]=step.peak[O::supply]=1.;
  step.peak[O::ring]=step.peak[O::ring_wave]=2.;
  step.peak[O::wave_excess]=3.;
  const double H=G::proposal(window,rate,step.peak,.4,1.);
  G trial;
  check(H*rate.full>1. && H*rate.full<=G::envelope &&
        trial.begin(window,rate,step.peak,.4,1.,H),"bounded interval");
  auto review=[&](G& guard,G::Point p,bool veto) {
    return guard.audit(p,H*rate.full,H*rate.transport,H*step.peak[O::ring],rate.guard,veto);
  };
  for(auto p:{G::u0,G::w1,G::v1,G::w2,G::v2,G::w3,G::v3})
    check(review(trial,p,false) && trial.close(p),"ordered physical checks");
  check(!trial.complete(),"source check still required");
  auto failed=trial;
  check(!review(failed,G::source,true) && !failed.close(G::source) && !failed.complete(),
        "late opening veto discards all segments");
  check(review(trial,G::source,false) && trial.close(G::source) && trial.complete(),"source accepted");
}

void faces() {
  auto spec=test::test_thermophysical_spec();
  spec.species.assign(2,test::test_air());
  spec.species[1].stable_name="other";
  for(auto& s:spec.species) {
    s.molecular_weight=kUniversalGasConstant/250.;
    s.nasa7_low[1]=s.nasa7_high[1]=1.e-4;
  }
  const TransportedScalarSpec order{"air",TransportedScalarRole::species};
  SupersonicGas gas;
  check(bool(SupersonicGas::compile(spec,{&order,1},gas)),"gas");
  const double y=.25;
  auto state=[&](double vx) {
    GasFace q{};
    q.fractions={&y,1};
    q.temperature_k=400.;
    q.pressure_pa=1.e5;
    q.velocity={vx,0.,0.};
    double h{},cp{},r{};
    check(bool(gas.thermo().mixture_enthalpy(q.temperature_k,q.fractions,h,cp,r)),"heat");
    q.density=q.pressure_pa/(r*q.temperature_k);
    q.gamma=cp/(cp-r);
    q.sound_speed=std::sqrt(q.gamma*r*q.temperature_k);
    q.energy_density=q.density*(h+.5*vx*vx)-q.pressure_pa;
    return q;
  };
  OpeningAudit audit;
  audit.init(1,gas);
  for(int side=0;side<6;++side)
    check(audit.direction(0,side,true,side==5?-1.:0.,0.),"initial");
  for(int side=0;side<5;++side) {
    const double x=side%2?-1.:1.;
    check(audit.direction(0,side,false,x,0.) && audit.direction(0,side,false,0.,0.) &&
          !audit.direction(0,side,false,-x,0.),"independent sides and quiet crossing");
  }
  audit.reset();
  check(audit.direction(0,0,false,-1.,0.) && !audit.direction(0,5,false,1.,0.) &&
        !audit.direction(0,-1,false,-1.,0.),"restore start only");

  const Real3 n{1.,0.,0.};
  GasPort port{};
  port.kind=GasPortKind::characteristic;
  port.reference=state(0.);
  const auto air=port.reference;
  auto wave=[&](double mid,bool initial) {
    OpeningStep step;
    step.audit=&audit;
    if(initial) step.opening.resize(1);
    metric::AcousticTrace t{};
    check(metric::acoustic_trace(gas.thermo(),n,state(mid),air,t),"star");
    metric::ProjectionFlux f{};
    f.pressure=t.state.pressure_pa;
    f.normal_velocity=t.speed;
    f.response.owner=t.derivative;
    const double guard=imex::boundary(air,n,&port,air.pressure_pa,f.pressure,t.speed);
    step.face(0,n,air,&port,OutletResponse::characteristic,f,guard,gas.thermo(),
              air.pressure_pa,{mid,0.,0.},1);
    check(!OpeningStep::veto(step.peak) && step.peak[OpeningStep::trigger],"old far field");
    return step.peak[OpeningStep::passive_veto]==0.;
  };
  audit.init(1,gas);
  check(wave(0.,true) && wave(-4.,false) && !wave(4.,false),"real donor reversal");
  audit.reset();
  check(wave(4.,false),"repeat from quiet");

  port.kind=GasPortKind::mass_flux_inlet;
  port.direction={-1.,0.,0.};
  auto inlet=[&](double ui,double g) {
    audit.init(1,gas);
    OpeningStep step;
    step.audit=&audit;
    step.opening.resize(1);
    port.mass_flux_kg_m2_s=g;
    const auto q=state(ui);
    GasFace b{};
    check(bool(point::normal_mass_inlet(port,q,1.,ui,b)),"mass root");
    metric::ProjectionFlux f{};
    f.pressure=b.pressure_pa;
    f.normal_velocity=b.velocity.x;
    f.gas.mass=-g;
    const double guard=imex::boundary(q,n,&port,q.pressure_pa,f.pressure,f.normal_velocity);
    step.face(0,n,q,&port,OutletResponse::native,f,guard,gas.thermo(),q.pressure_pa,q.velocity,1);
    check(!OpeningStep::veto(step.peak) && step.peak[OpeningStep::supply],"old supply");
    return step.peak[OpeningStep::passive_veto]==0.;
  };
  check(inlet(-5.,5.) && !inlet(-40.,1.e-4),"physical impedance derivative");
}
} // namespace

int main() {
  faces();
  segments();
}
