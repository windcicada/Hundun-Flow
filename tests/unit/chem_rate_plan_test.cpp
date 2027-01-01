// SPDX-License-Identifier: Apache-2.0
#include "chem_material_detail.hpp"
#include "cantera.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using namespace hundun;
using Gas=detail::GasMechanism;
using Seven=std::array<double,7>;
struct State {
  double t,p;
  std::array<double,6> y;
};
void check(bool ok,const char* why) { if(!ok) throw std::runtime_error(why); }
bool equal(double a,double b) { return std::isfinite(a) && !std::memcmp(&a,&b,sizeof a); }

void verify(const char* path,const char* sha) {
  Gas gas;
  ThermophysicalSpec spec;
  check(bool(gas.open(path,"jl4",sha,"N2",spec)) && gas.planned_rates(),"missing volume plan");
  const auto view=gas.phase_view();
  check(view && gas.names()==std::vector<std::string>{"CH4","O2","CO2","CO","H2O","H2","N2"},
        "wrong GTMC species or closure");
  chemistry::CanteraBackendConfig cfg;
  cfg.mechanism={path,sha,"jl4"};
  cfg.chemistry={1.e-10,1.e-14,5000};
  cfg.continuous_enthalpy=true;
  cfg.species_names=view.identity->species_names;
  cfg.dependent=view.closure;
  auto runtime=std::make_shared<chemistry::CanteraBackendRuntime>(cfg);
  // Alternate full and rate-only requests against one direct reference.
  chemistry::CanteraWorkspacePool pool(runtime,1);
  auto direct=chemistry::make_cantera_backend(cfg,pool);
  check(pool.workspaces_are_distinct() &&
        portable::same_gas_identity(*view.identity,direct->gas_identity()),"gas identity");
  unsigned calls=0;
  auto query=[&](const State& s,bool full) {
    Seven y{},ref{},out{},d{},h{};
    check(bool(gas.composition({s.y.data(),6},{y.data(),7})),"expand");
    const portable::GasQuery q{{0,1,1},view.identity->composition_fingerprint,
        portable::GasStateCoordinates::pressure_temperature,s.p,0.,s.t,y.data(),7};
    portable::GasQueryOutput ref_out{{},d.data(),h.data(),ref.data(),7};
    check((full?direct->query_gas(q,ref_out):direct->query_rates(q,ref_out))==portable::Status::success,
          "reference query");
    if(full) {
      portable::GasQueryOutput v{{},d.data(),h.data(),out.data(),7};
      check(view.query->query_gas(q,v)==portable::Status::success,"full");
    } else check(bool(gas.production(s.p,s.t,{s.y.data(),6},out.data())),"rates");
    for(std::size_t i=0;i<7;++i) {
      const double got=out[full?i:view.transport_slot(i)];
      if(!equal(ref[i],got)) {
        std::fprintf(stderr,"call=%u full=%d T=%a p=%a species=%zu direct=%a plan=%a\n",
                     calls,int(full),s.t,s.p,i,ref[i],got);
        throw std::runtime_error("different source");
      }
    }
    ++calls;
  };
  // Get the actual represented density through a thermo-only call. It never
  // touches the rate history. Walk adjacent pressures to make rho bit-equal.
  auto density=[&](const State& s) {
    portable::GasSample v;
    check(bool(gas.sample(s.p,s.t,{s.y.data(),6},v)),"density");
    return v.density_kg_per_m3;
  };
  unsigned pairs=0;
  for(double t:{975.,1000.,1493.,2021.}) {
    for(double c:{0.,2.5e-12,2.e-11,2.e-9}) {
      // Concentration in kmol/m^3 on either side of 1e-11 and 1e-9.
      constexpr double rho=.25;
      State a{t,1.e5,{c*gas.weights()[0]/rho,.087,.095,.025,.094,c*gas.weights()[5]/rho}};
      State b{t+137.,1.1e5,{.008,.054,.055,.041,.061,.003}};
      State z{t,1.e5,{.032,.12,.19,.012,.08,.041}};
      a.p*=rho/density(a);
      z.p*=rho/density(z);
      for(unsigned k=0;k<256;++k) {
        const double x=density(a),y=density(z);
        if(equal(x,y)) break;
        double& p=x<y?a.p:z.p;
        p=std::nextafter(p,std::numeric_limits<double>::infinity());
      }
      check(equal(density(a),density(z)) && std::abs(density(a)-rho)<1.e-12 && a.p!=z.p,"rho pair");
      for(bool full:{false,true}) {
        query(a,full); query(b,!full); query(z,full);
      }
      ++pairs;
    }
  }
  check(pairs==16 && calls==96,"query count");
}
}
int main(int argc,char** argv) {
  try {
    check(argc==3,"usage: chem_rate_plan_test mechanism.yaml sha");
    verify(argv[1],argv[2]);
  } catch(const std::exception& e) {
    std::fprintf(stderr,"chem_rate_plan: %s\n",e.what());
    return 2;
  }
}
