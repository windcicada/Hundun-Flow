// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "io_coast_screen_detail.hpp"

#include "chem_reactor_detail.hpp"
#include "chem_coast_detail.hpp"
#include "chem_dvode_detail.hpp"
#include "pdf_transport_detail.hpp"
#include "pdf_moment_detail.hpp"
#include "pdf_tcr_detail.hpp"
#include <type_traits>
#include "pdf_gas_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "flow_velocity_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace hundun::detail {

// Compressible JL4, four physical fields and one noise-reduction field.
// Transport weights, kinetic weights and thermal tables are distinct inputs.
struct ReactingModel {
  JlReactor reactor;
  JlVode solver;
  PdfState<JlSpecies::count,JlSpecies::fields>::Recovery thermal;
  double reference_pressure;
  comb::PdfIem mixing;
  float epsilon;
  PdfGas* gas{};
  bool scheme_d{}, compressible{true}, acoustic{};
};

// Linear counts are common to the ranks. Chemistry and limits are local.
struct ReactingWork {
  long long solves, iterations, active, steps, evaluations, jacobians, limited;
  long long temperature_skips{};
  PdfPower heat{};
  float defect; // global pre-closure mass defect after transport
  int status;   // local integrator failure, zero on success
  bool report_thermal{};
  float delta_t{},relative_rho{};
};

struct ReactingFields {
  using Cell = PdfState<JlSpecies::count,JlSpecies::fields>;
  std::vector<float*> scalar;
  float *temperature, *density, *heat; // [cell][auxiliary,physical...]
  const float* pressure;
  const int* flag;

  void load(int p, Cell::Scalar& auxiliary, Cell::Ensemble& fields) const {
    for (int j=0; j<8; ++j) {
      auxiliary[j] = scalar[j][p];
      for (int i=0; i<4; ++i) fields[i][j] = scalar[8*(i+1)+j][p];
    }
  }

  // The low-Mach split refreshes the reactor state after the mixing substep.
  // The auxiliary increment precedes the second physical mass closure.
  bool react(int p, bool eligible, const ReactingModel& model,
             ReactingWork& work, std::array<double,8>& source) const {
    Cell::Scalar auxiliary;
    Cell::Ensemble fields;
    load(p,auxiliary,fields);
    if (!model.scheme_d)
      work.defect = std::max(work.defect,Cell::close(fields,model.reactor.mechanism.weight,JlSpecies::n2));
    std::array<float,5> t, rho, release;
    if (model.scheme_d) {
      Cell::Thermal state{};
      const double eos=model.acoustic ? pressure[p] : model.reference_pressure;
      if (!Cell::refresh(model.thermal,auxiliary,fields,eos,
                         model.reference_pressure,flag[p]==1,state)) return false;
      t=state.temperature;
      rho=state.density;
      if (work.report_thermal && eligible) {
        for (int j=1;j<=JlSpecies::fields;++j) {
          work.delta_t=std::max(work.delta_t,std::abs(t[j]-temperature[5*p+j]));
          work.relative_rho=std::max(work.relative_rho,std::abs(rho[j]-density[5*p+j])/rho[j]);
        }
      }
      if (state.limited) {
        work.limited+=state.limited;
        scalar[7][p]=auxiliary[7];
        for (int i=0;i<4;++i) scalar[8*(i+1)+7][p]=fields[i][7];
      }
    } else {
      std::copy_n(temperature+5*p,5,t.begin());
      std::copy_n(density+5*p,5,rho.begin());
    }
    std::copy_n(heat+5*p,5,release.begin());
    auto integrate = [&](std::size_t, const Cell::Reactor&, const JlRates& rates,
                         Cell::Moles& moles, double dt) {
      JlVode::Work stats{};
      ++work.active;
      if (!model.solver.advance(rates,moles,dt,stats)) {
        work.status = stats.status;
        return false;
      }
      work.steps += stats.steps;
      work.evaluations += stats.evaluations;
      work.jacobians += stats.jacobians;
      return true;
    };
    const float pressure_pa=(model.compressible || model.acoustic) ? pressure[p] : float(model.reference_pressure);
    if (!model.reactor.advance<JlSpecies::fields>(SolverMode::coast,auxiliary,fields,t,rho,
                                  release,pressure_pa,eligible,integrate,source,
                                  &work.temperature_skips)) return false;
    std::copy(release.begin(),release.end(),heat+5*p);
    for (int j=0; j<7; ++j) {
      scalar[j][p] = auxiliary[j];
      for (int i=0; i<4; ++i) scalar[8*(i+1)+j][p] = fields[i][j];
    }
    return true;
  }

  // Take the moments before any temperature floor modifies the enthalpies.
  bool refresh(int p, const ReactingModel& model, Cell::Thermal& state,
               float* mean, float* variance) const {
    Cell::Scalar auxiliary;
    Cell::Ensemble fields;
    load(p,auxiliary,fields);
    const float pressure_pa=(model.compressible || model.acoustic) ? pressure[p] : float(model.reference_pressure);
    if (!Cell::refresh(model.thermal,auxiliary,fields,pressure_pa,
                       model.reference_pressure,flag[p]==1,state)) return false;
    for (int j=0; j<8; ++j) {
      const float m = state.carrier.mean[j];
      mean[8*p+j] = m;
      if (variance) {
        float square = 0.f;
        for (int i=1; i<=4; ++i) {
          const float x = scalar[8*i+j][p];
          square += x*x;
        }
        variance[8*p+j] = std::max(0.f,.25f*square-m*m);
      }
    }
    if (state.limited) {
      scalar[7][p] = auxiliary[7];
      for (int i=0; i<4; ++i) scalar[8*(i+1)+7][p] = fields[i][7];
    }
    std::copy_n(state.temperature.begin(),5,temperature+5*p);
    std::copy_n(state.density.begin(),5,density+5*p);
    if (flag[p]!=1) std::fill_n(heat+5*p,5,0.f);
    return true;
  }
};

// Bilger's numerator uses specific mole numbers in JL4 order. Preserve
// the order of the elemental sums and the signed, unclipped result.
struct ReactingStreams {
  float carbon, hydrogen, oxygen;

  float denominator() const { return 2.f*carbon+.5f*hydrogen+oxygen; }

  float fraction(const float* x) const {
    const float c = x[0]+x[2]+x[3];
    const float h = 4.f*x[0]+2.f*x[4]+2.f*x[5];
    const float o = 2.f*x[1]+2.f*x[2]+x[3]+x[4];
    return ((2.f*c+.5f*h)+(oxygen-o))/denominator();
  }
};

// Trial storage is component-major for f and fold. Eight PDF components
// per field follow the six flow slots. Boundary values have a separate
// leading dimension. The predictor has formed the incoming residual scales,
// restored field zero and computed the stochastic forcing for this step.
// The caller checks array lengths and agrees on all controls across ranks.
// Discard the trial on failure. No chemistry is performed on halo copies.
template<class View, class Stage=std::nullptr_t>
bool advance_reacting(View& a, const ReactingModel& model, ReactingWork& work,
                      std::vector<PdfResult>* results=nullptr, CoastCpu* cpu=nullptr,
                      bool audit=false, Stage* stage=nullptr) {
  constexpr bool coupled=!std::is_same_v<Stage,std::nullptr_t>;
  work = {};
  const PdfLayout box{a.nx,a.ny,a.nz};
  const ReactingStreams streams{*a.f("f_c1"),*a.f("f_h1"),*a.f("f_o2")};
  if (model.reactor.dt!=double(a.dt) || (!model.gas && !model.solver.solve) ||
      !*a.i("bilger_format") || !(streams.denominator()>0.f)) return false;
  float* f = a.f("f");
  const auto n = a.n;
  const auto* previous_field = a.f("fold");
  const auto* noise = a.f("stochastic_source");
  const auto* tol = a.f("tol");
  const auto* scale = a.f("rnorm");
  const auto* limit = a.i("icycl");
  const auto* tvd = a.i("tvd");
  const auto* marked = a.i("inlet");
  const std::vector<unsigned char> inlet(marked,marked+n);
  PdfGrid grid{{a.nx,a.ny,a.nz},{{
      {a.f("w1"),a.f("gi"),a.f("x"),{a.f("b11"),a.f("b12"),a.f("b13")}},
      {a.f("w2"),a.f("gj"),a.f("y"),{a.f("b21"),a.f("b22"),a.f("b23")}},
      {a.f("w3"),a.f("gk"),a.f("z"),{a.f("b31"),a.f("b32"),a.f("b33")}}}},
      a.f("ajc"),a.f("rho"),a.f("visc"),a.f("gam_sgs"),a.f("imbflag_real"),
      a.i("imbmark"),inlet.data(),model.compressible && !model.acoustic ? a.f("dpdt") : nullptr,{f,f+n,f+2*n},
      {a.f("dpdx"),a.f("dpdy"),a.f("dpdz")}};
  const PredictorBoundary bc{box,{a.f("x"),a.f("y"),a.f("z")},a.i("imbflag"),
      {a.i("ibs"),a.i("ibn"),a.i("ibw"),a.i("ibe"),a.i("ibl"),a.i("ibr")},
      {a.f("fsth"),a.f("fnth"),a.f("fwst"),a.f("fest"),a.f("flft"),a.f("frht")},
      a.high("fsth")-a.low("fsth")+1};
  const auto& plan=a.pdf;
  std::vector<std::array<int,2>> outlets;
  PdfPatches patch{{a.ny+4,a.nz+4,a.nx+4},bc.marker,bc.data,bc.fields,
                         plan.mapping(),plan.components};
  ReactingFields fields{{},a.f("field_temperature"),a.f("field_density"),
                        a.f("field_hdot"),a.f(model.acoustic ? "absolute_p" : "p"),bc.fluid};
  if (!model.gas && plan.scalars!=JlSpecies::slots) return false;
  fields.scalar.resize(plan.scalars);
  const auto offset=std::size_t(plan.flow)*n;
  const PdfColumns data{f+offset,previous_field+offset,noise,scale+plan.flow,tol+plan.flow,
                        limit+plan.flow,tvd+plan.flow,int(n)};
  for (int j=0;j<plan.scalars;++j)
    fields.scalar[j]=data.value+std::size_t(j)*n;
  PdfTime time{a.dt,a.small,model.epsilon,model.mixing,model.scheme_d};
  if constexpr (std::is_same_v<View,CoastBlock>) {
    if(a.isentropic_outlet){
      bc.faces([&](int,int,int p,int q,int mark){
        if(mark==-2 && bc.fluid[p]==1)outlets.push_back({p,q});
      });
      patch.outlets=&outlets;
    }
    if(!a.fuel_patch.empty()) {
      grid.feed=a.fuel_patch.data()+plan.flow;
      grid.supply=a.f("start_gj");
    }
    if(audit) {
      work.heat.inventory=a.d("acoustic_mass");
      patch.heat=&work.heat;
    }
    time.current_overlap=a.aligned_gas();
    time.device=a.device;
  }
  if constexpr (coupled) {
    if (!stage || !stage->prepare(a,model,fields,time)) return false;
  }
  auto tick=cpu ? CoastCpu::now() : 0.;
  if (!transport_fields(plan,grid,time,data,patch,a.linear(),work.solves,work.iterations,results))
    return false;
  if constexpr (std::is_same_v<View,CoastBlock> && !coupled) {
    if (a.conservative_pdf &&
        !align_moment(a,fields,model.reactor.mechanism.weight,work.defect)) return false;
  }

  if (cpu) {
    cpu->scalar.record(tick);
    tick=CoastCpu::now();
  }
  if (model.scheme_d) {
    if constexpr (std::is_same_v<View,CoastBlock>) {
      if (a.shared) {
        if (!a.shared->apply(a)) return false;
      } else {
        work.report_thermal=a.first_tcr_report || *a.i("istep")%100==0;
        if (!mix_tcr(a,model,fields,work.defect)) return false;
      }
      if (cpu) {
        cpu->mixing.record(tick);
        tick=CoastCpu::now();
      }
    } else return false;
  }
  using Cell = ReactingFields::Cell;
  auto* rates = a.has("rdot") ? a.d("rdot") : nullptr;
  auto* previous = a.has("prev_rdot") ? a.f("prev_rdot") : nullptr;
  if (rates) std::fill_n(rates,plan.components*n,0.);
  if (previous) std::fill_n(previous,plan.components*n,0.f);
  bool failed = false;
  box.each(0,[&](const int*, int p, int) {
    if (failed) return;
    const bool eligible = Cell::allowed(fields.flag,p,a.sy,a.sz);
    std::array<double,JlSpecies::components> linked{};
    bool ok;
    if constexpr (coupled) ok=stage->react(p,eligible,fields,model,work,linked);
    else ok=model.gas ? model.gas->react(p,eligible,fields,a.dt,work,model.reactor.activation) :
                        fields.react(p,eligible,model,work,linked);
    if (!ok) {
      failed = true;
      return;
    }
    const auto* source=model.gas ? model.gas->source().data() : linked.data();
    for (int j=0; j<plan.components; ++j) {
      if (rates) rates[plan.components*p+j] = source[j];
      if constexpr (coupled) previous[plan.components*p+j] = stage->psr[j];
      else if (previous) previous[plan.components*p+j] = float(source[j]);
    }
  });
  if (a.maximum(failed ? 1.f : 0.f)>0.f) return false;
  if constexpr (coupled) stage->report(a,work);
  if (cpu) cpu->reactor.record(tick);
  work.defect = a.maximum(work.defect);
  if constexpr (std::is_same_v<View,CoastBlock>)
    if (work.report_thermal) report_tcr_thermal(a,work.delta_t,work.relative_rho);

  // Physical faces first, then two overlap layers and the physical edges.
  // The pressure outlet now copies its owner; during the implicit solve it
  // retained the existing ghost as a neighbor.
  for (int j=0; j<plan.scalars; ++j) {
    auto* x = fields.scalar[j];
    bc.faces([&](int side, int i, int p, int q, int mark) {
      if (mark==-1) x[q] = bc.data[side][bc.fields*i+6+j];
      else if (mark==-2 || mark==-3 || mark==-5 || mark==-6 || mark==-60) x[q] = x[p];
    });
  }
  auto& comm = a.linear();
  // Keep each tuple together and bound the size of a neighbor message.
  // The next thermal pass includes edges and corners. An interface must
  // supply Y and h from the same owner, including the diagonal blocks.
  // Finish purely physical edges first so a crossing halo wins last.
  if (time.current_overlap) for (auto* x : fields.scalar) bc.edges(x);
  for (int base=0; base<plan.scalars; base+=plan.components)
    comm.exchange(fields.scalar.data()+base,plan.components,2,2,time.current_overlap);
  if (!time.current_overlap) for (auto* x : fields.scalar) bc.edges(x);

  auto* mean = a.f("fsc");
  auto* variance = a.has("fsc2") ? a.f("fsc2") : nullptr;
  auto* heat = a.has("heat_fg") ? a.f("heat_fg") : nullptr;
  auto* temp = a.f("temp");
  auto* rho = a.f("rho");
  auto* drhodp = a.f("drhodp");
  box.each(1,[&](const int* pos, int p, int) {
    if (failed) return;
    if constexpr (coupled) stage->sync(p,fields);
    if (model.gas) {
      if (!model.gas->refresh(p,fields,mean,variance,temp[p],rho[p],drhodp[p])) {
        failed=true;
        return;
      }
    } else {
      Cell::Thermal u{};
      if (!fields.refresh(p,model,u,mean,variance)) {
        failed = true;
        return;
      }
      if (u.limited && pos[0]>=0 && pos[0]<box.nx && pos[1]>=0 &&
          pos[1]<box.ny && pos[2]<box.nz && pos[2]>=0) work.limited += u.limited;
      temp[p] = u.carrier.temperature;
      rho[p] = u.carrier.density;
      drhodp[p] = (model.compressible || model.acoustic) ? u.drhodp : 0.f;
    }
    if (heat) {
      float sum = 0.f;
      for (int i=1; i<=plan.fields; ++i) sum += fields.heat[plan.groups*p+i];
      heat[p] = sum/float(plan.fields); // signed physical-field average
    }
  });
  if (a.maximum(failed ? 1.f : 0.f)>0.f) return false;
  // Moment arrays are cell-major, in mechanism order.
  std::vector<float*> moments;
  moments.reserve(2*plan.components);
  for (auto* data : {mean,variance})
    if (data) for (int j=0; j<plan.components; ++j) moments.push_back(data+j);
  comm.exchange(moments.data(),int(moments.size()),2,2,time.current_overlap,plan.components);
  float* thermal[] = {drhodp,rho,temp,heat};
  comm.exchange(thermal,heat ? 4 : 3,2,1);
  bc.edges(temp);
  bc.edges(rho);
  a.exchange(rho,2);
  a.exchange(temp,1);

  // The low-Mach deck selects the auxiliary density before centering it.
  // The paired compressible deck centers the harmonic density first.
  auto* rhobar = a.f("rhobar");
  const auto* rhold = a.f("rhold");
  auto* drhodt = a.f("drhodt");
  auto* total = a.has("sumn") ? a.f("sumn") : nullptr;
  for (int p=0; p<n; ++p) {
    Cell::Thermal state_at_p{};
    state_at_p.carrier.density = rho[p];
    state_at_p.density[0] = fields.density[plan.groups*p];
    const auto history = Cell::history(state_at_p,rhold[p],a.dt);
    if constexpr (coupled) {
      rhobar[p]=history.rhobar;
      drhodt[p]=(state_at_p.density[0]-stage->old_density[p])/a.dt;
    } else {
      rhobar[p] = (model.compressible || model.acoustic) ? history.rhobar : .5f*(history.rho+rhold[p]);
      if (!model.acoustic) rho[p] = history.rho;
      drhodt[p] = history.drhodt;
    }
    if (total) {
      float sum = 0.f;
      for (int j=0; j<plan.species; ++j) sum += mean[plan.components*p+j];
      total[p] = sum;
    }
    if constexpr (coupled) f[4*n+p]=stage->fraction(mean+plan.components*p);
    else f[4*n+p] = model.gas ? model.gas->fraction(mean+plan.components*p) :
                                 streams.fraction(mean+plan.components*p);
  }
  a.exchange(drhodp,1);
  return true;
}

}  // namespace hundun::detail
