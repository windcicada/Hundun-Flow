// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "pdf_kerosene_detail.hpp"
#include "pdf_volume_detail.hpp"
#include "flow_grid_detail.hpp"
#include "flow_storage_detail.hpp"
#include "turb_vreman_detail.hpp"

#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "thermo_kerosene_detail.hpp"

#include <cstdio>
#include <limits>
#include <type_traits>

namespace hundun::detail {

extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;

namespace {
using Cell=PdfState<7,4>;
constexpr double oxygen_ratio=.264f; // n(O2)/n(N2) for the paired air stream

struct Species {
  int h2,h2o,co,co2,o2,n2,fuel;
  explicit Species(const PdfPlan& plan) {
    const auto& i=plan.inverse;
    h2=i[0]; h2o=i[1]; co=i[2]; co2=i[3]; o2=i[4]; n2=i[5]; fuel=i[6];
  }
  explicit Species(const CoastKerosene& gas) : Species(gas.plan()) {}
  void bound(Cell::Scalar& y,const Cell::Moles& w,float small) const {
    double sum=0.;
    for (int j=0;j<7;++j) {
      if (!std::isfinite(y[j]) || y[j]<0.f) y[j]=0.f;
      sum+=double(y[j])*w[j];
    }
    if (sum<=small) {
      std::fill_n(y.begin(),7,0.f);
      y[o2]=float(1./(w[o2]+w[n2]/oxygen_ratio));
      y[n2]=float(1./(oxygen_ratio*w[o2]+w[n2]));
    } else if (sum>1.+double(small)) {
      const double scale=1./sum;
      for (int j=0;j<7;++j) y[j]=float(double(y[j])*scale);
    } else if (sum<1.-double(small)) {
      y[n2]+=float((1.-sum)/w[n2]);
    }
  }

  // Keep the transported atom totals when the four reactor increments
  // consume more of a trace species than the auxiliary mixture contains.
  // Specific amounts are kmol/kg. Only this seven-species mechanism has
  // one fuel, two carbon products and two hydrogen products.
  bool feasible(const Cell::Scalar& y,const Cell::Moles& w,Cell::Scalar& t) const {
    const double carbon=12.*y[fuel]+y[co]+y[co2];
    const double pair=11.5*y[fuel]+y[h2]+y[h2o];
    const double oxygen=2.*y[o2]+y[co]+2.*y[co2]+y[h2o];
    // Keep the proposed fuel extent unless carbon cannot be oxidized
    // even to CO. The incoming mixture is itself a feasible point.
    const double lo=std::clamp((carbon-oxygen)/12.,0.,double(y[fuel]));
    const double x=std::clamp(double(t[fuel]),lo,double(y[fuel]));
    const double b=std::max(0.,carbon-12.*x),d=std::max(0.,pair-11.5*x);
    const double a=std::max(0.,oxygen-b);

    // z = CO2, v = H2O. Minimize the sum of squared mass-fraction
    // changes at fixed x on the rectangle cut by z + v <= a.
    const auto square=[](double r){return r*r;};
    const double g=.25*square(w[o2]);
    const double u=square(w[co2])+square(w[co])+g;
    const double l=square(w[h2o])+square(w[h2])+g;
    const double h=g*(a-2.*t[o2]);
    const double s=square(w[co2])*t[co2]+square(w[co])*(b-t[co])+h;
    const double r=square(w[h2o])*t[h2o]+square(w[h2])*(d-t[h2])+h;
    double best=std::numeric_limits<double>::infinity(),z=0.,v=0.;
    const auto try_pair=[&](double i,double j){
      const double cost=square(w[co2]*(i-t[co2]))+square(w[co]*(b-i-t[co]))+
          square(w[h2o]*(j-t[h2o]))+square(w[h2]*(d-j-t[h2]))+
          g*square(a-i-j-2.*t[o2]);
      if(cost<best){best=cost;z=i;v=j;}
    };
    const double det=u*l-g*g;
    const double i=(s*l-r*g)/det,j=(r*u-s*g)/det;
    if(i>=0. && i<=b && j>=0. && j<=d && i+j<=a) try_pair(i,j);
    else {
      for(double q:{0.,std::min(b,a)})
        try_pair(q,std::clamp((r-g*q)/l,0.,std::min(d,a-q)));
      for(double q:{0.,std::min(d,a)})
        try_pair(std::clamp((s-g*q)/u,0.,std::min(b,a-q)),q);
      const double lower=std::max(0.,a-d),upper=std::min(a,b);
      if(lower<=upper){
        const double q=std::clamp((s-r+(l-g)*a)/(u+l-2.*g),lower,upper);
        try_pair(q,a-q);
      }
    }
    if(!std::isfinite(best))return false;
    t[fuel]=float(x);
    t[co]=float(b-z); t[co2]=float(z);
    t[h2]=float(std::max(0.,d-v)); t[h2o]=float(v);
    t[o2]=float(.5*std::max(0.,a-z-v)); t[n2]=y[n2];
    return true;
  }

  float fraction(const float* x,const ReactingStreams& stream) const {
    const float carbon=x[co]+x[co2]+12.f*x[fuel];
    const float hydrogen=2.f*x[h2]+2.f*x[h2o]+23.f*x[fuel];
    const float oxygen=x[h2o]+x[co]+2.f*x[co2]+2.f*x[o2];
    return (2.f*carbon+.5f*hydrogen+(stream.oxygen-oxygen))/stream.denominator();
  }
};

template<class T>
T* buffer(CoastBlock& a,const char* name,int size) {
  if (!a.has(name)) return a.arrays[name].allocate<T>(size);
  return a.arrays.at(name).get<T>(size);
}

// Each call fixes T, density and all composition-dependent coefficients
// before DVODE's Newton trials. A failed RHS invalidates the whole step.
struct Rates {
  CoastKeroseneRates kernel;
  mutable bool valid=true;
  void operator()(double* y,double* dy) const noexcept {
    Cell::Moles trial,rate;
    std::copy_n(y,trial.size(),trial.begin());
    if (!valid || !kernel.evaluate(trial,rate)) {
      valid=false;
      std::fill_n(dy,trial.size(),0.);
      return;
    }
    std::copy(rate.begin(),rate.end(),dy);
  }
};

// Paired signs do not cancel when the four gradients and TVD weights differ.
// Match the deterministic moment plus the ensemble chemical increment.
// For each independent species the least-change nonnegative projection is
// x_i = max(y_i - shift, 0), with sum(x_i) = 4 * target. The enthalpy
// shift is unconstrained and leaves all pairwise differences intact.
bool match_moment(const Cell::Scalar& target, Cell::Ensemble& y,
                  const Cell::Moles& weight, int inert,bool shift_h=true) {
  constexpr int count=std::tuple_size_v<Cell::Ensemble>;
  double rest[count]{}, base=0.;
  for (int j=0;j<8;++j) {
    if (j==inert || (!shift_h && j==7)) continue;
    // Subtract the largest entry first so a trace target remains
    // representable even if one field carries the entire species.
    double top=j==7 ? 0. : y[0][j];
    if (j!=7) for (const auto& field:y) top=std::max(top,double(field[j]));
    double sum=0.;
    for (const auto& field:y) sum+=field[j]-top;
    const double total=count*double(target[j]);
    double shift=(sum-total)/count;
    if (j==7) {
      for (auto& field:y) field[j]=float(field[j]-shift);
      continue;
    }
    if (total==0.) {
      for (auto& field:y) field[j]=0.f;
      continue;
    }
    for (int active=count;active>1;) {
      int kept=0;
      sum=0.;
      for (const auto& field:y) if (field[j]-top>shift) {
        ++kept;
        sum+=field[j]-top;
      }
      if (kept==active) break;
      if (!kept) return false;
      active=kept;
      shift=(sum-total)/active;
    }
    base+=target[j]*weight[j];
    for (int i=0;i<count;++i) {
      y[i][j]=float(std::max(0.,(y[i][j]-top)-shift));
      rest[i]+=y[i][j]*weight[j];
    }
  }
  // A negative nitrogen remainder requires contracting the deviations
  // about the target, never independently normalizing the realizations.
  const double peak=*std::max_element(rest,rest+count);
  if (peak>1.) {
    if (base>1.+std::numeric_limits<float>::epsilon()) return false;
    const double factor=base<1. ? (1.-base)/(peak-base) : 0.;
    for (auto& field:y)
      for (int j=0;j<7;++j) if (j!=inert)
        field[j]=float((1.-factor)*target[j]+factor*field[j]);
  }
  for (auto& field:y) {
    double used=0.;
    for (int j=0;j<7;++j) if (j!=inert) used+=field[j]*weight[j];
    field[inert]=float(std::max(0.,1.-used)/weight[inert]);
  }
  return true;
}

struct Stage {
  const CoastKerosene& gas;
  Species id;
  ReactingStreams streams;
  PdfLiquid liquid;
  float small;
  // Bit 0 marks a reactor admitted only by the wider inlet window.
  // Bit 1 marks one also admitted by the historical kerosene gate.
  int* activation;
  const float *carrier_t,*carrier_rho;
  std::vector<float> old_density;
  std::array<float,8> psr{};

  // Track the finite-sample drift and the ensemble variance independently.
  // All integrals use the incoming physical mass, excluding ghosts.
  const float* volume;
  const float *odd{},*start{};
  int stride{};
  double response[3]{};
  double budget[8]{};
  float error[2]{};
  void measure(int p,const Cell::Scalar& target,const Cell::Ensemble& y,bool after) {
    const double mass=double(carrier_rho[p])*volume[p];
    const int offset=after ? 4 : 0;
    for (int j=0;j<8;++j) {
      const int h=j==7;
      const double w=h ? 1. : gas.weight()[j];
      double avg=0.,square=0.;
      for (const auto& f:y) avg+=.25*double(f[j]);
      for (const auto& f:y) {
        const double d=(f[j]-avg)*w;
        square+=.25*d*d;
      }
      const double gap=std::abs(avg-target[j])*w;
      budget[offset+h]+=mass*gap;
      budget[offset+2+h]+=mass*square;
      if (after) error[h]=std::max(error[h],float(gap));
    }
  }

  Stage(CoastBlock& a,const CoastKerosene& chemistry,const CoastSprayState& spray)
    : gas(chemistry), id(gas), streams{*a.f("f_c1"),*a.f("f_h1"),*a.f("f_o2")},
      liquid{spray.mass_kg_s.data(),spray.heat_w.data(),
             gas.plan().inverse[id.fuel],float(gas.weight()[id.fuel])},
      small(a.small), activation(a.arrays["kerosene_activation"].allocate<int>(a.n)),
      carrier_t(a.f("temp")), carrier_rho(a.f("rho")),
      old_density(carrier_rho,carrier_rho+a.n), volume(a.f("ajc")) {}

  float fraction(const float* x) const { return id.fraction(x,streams); }

  bool prepare(CoastBlock& a,const ReactingModel& model,const ReactingFields& fields,
               PdfTime& time) {
    time.liquid=&liquid;
    if (a.has("kappa")) {
      time.cd=a.f("tcr_cd");
      time.root=a.f("kappa");
    }
    if (a.has("spray_odd")) {
      odd=a.f("spray_odd");
      start=a.f("fold")+a.pdf.first_physical()*a.n;
      stride=a.n;
    }
    bool valid=true;
    const PdfLayout box{a.nx,a.ny,a.nz};
    const auto* mean=a.f("fsc");
    float* history=a.f("fold")+a.pdf.flow*a.n;
    // Reset field zero only after the input norms have used the incoming
    // slots. Both ends of drho/dt must use the same mean-field estimator.
    box.each(1,[&](const int*,int p,int) {
      Cell::Scalar aux{};
      for (int j=0;j<8;++j) fields.scalar[j][p]=history[j*a.n+p]=aux[j]=mean[p*8+j];
      if (fields.flag[p]!=1) return;
      float t;
      if (!model.thermal.invert(aux,model.acoustic ? fields.pressure[p] : model.reference_pressure,old_density[p],t)) {
        valid=false;
        return;
      }
      fields.temperature[p*gas.plan().groups]=t;
      fields.density[p*gas.plan().groups]=old_density[p];
    });
    return a.minimum(valid ? 1.f : 0.f)>0;
  }

  bool interval(const Cell::Scalar& before,float t,float rho,const ReactingModel& model,
                Cell::Scalar& y,float& heat,ReactingWork& work) const {
    heat=0.f;
    if (!pdf_reaction_temperature(t) || !(before[id.fuel]>1.e-16)) return true;
    Rates rates{};
    Cell::Moles initial;
    for (int j=0;j<7;++j) initial[j]=std::max(0.,double(before[j]));
    if (!gas.prepare(t,rho,initial,rates.kernel)) return false;
    auto output=initial;
    JlVode::Work stats{};
    ++work.active;
    if (!model.solver.advance(rates,output,model.reactor.dt,stats) || !rates.valid) {
      work.status=stats.status;
      return false;
    }
    work.steps+=stats.steps;
    work.evaluations+=stats.evaluations;
    work.jacobians+=stats.jacobians;
    double delta_h=0.;
    for (int j=0;j<7;++j) {
      delta_h+=(output[j]-initial[j])*gas.formation()[j];
      y[j]=float(output[j]);
      if (!std::isfinite(y[j])) return false;
    }
    heat=float(-delta_h*double(rho)/model.reactor.dt);
    return std::isfinite(heat);
  }

  bool chemistry(int p,bool fluid,bool eligible,const ReactingFields& s,
                 const ReactingModel& model,ReactingWork& work,std::array<double,8>& source,
                 Cell::Scalar& aux,Cell::Ensemble& physical) {
    Cell::Thermal before{};
    if (!Cell::refresh(model.thermal,aux,physical,model.acoustic ? s.pressure[p] : model.reference_pressure,
                       model.reference_pressure,fluid,before)) return false;
    work.limited+=before.limited;
    auto* release=s.heat+5*p;
    activation[p]=0;
    std::fill_n(release,5,0.f);
    psr.fill(0.f);
    if (eligible) {
      const auto& t=before.temperature;
      const auto& rho=before.density;
      auto reference=aux;
      auto next=physical;
      double heat=0;
      for (int i=0;i<5;++i) {
        const float old_t=i ? s.temperature[p*5+i] : carrier_t[p];
        const float old_rho=i ? s.density[p*5+i] : carrier_rho[p];
        work.delta_t=std::max(work.delta_t,std::abs(t[i]-old_t));
        work.relative_rho=std::max(work.relative_rho,std::abs(rho[i]-old_rho)/rho[i]);
        const auto previous_active=work.active;
        if (!interval(i ? physical[i-1] : aux,t[i],rho[i],model,
                      i ? next[i-1] : reference,release[i],work)) return false;
        if (work.active!=previous_active)
          activation[p]|=t[i]<800.f ? 1 : 2;
        if (i) heat+=double(release[i]);
      }
      // Field zero supplies the PSR comparison only. Its committed change
      // is the ensemble increment of the four physical realizations.
      release[0]=float(heat*.25);
      for (int j=0;j<7;++j) {
        psr[j]=float((double(reference[j])-aux[j])/model.reactor.dt);
        double x=0.,y=0.;
        for (int i=0;i<4;++i) { x+=physical[i][j]; y+=next[i][j]; }
        const double delta=.25*(y-x);
        aux[j]+=float(delta);
        source[j]=delta/model.reactor.dt;
      }
      physical=next;
    }
    return true;
  }

  // The physical reactors may exhaust more of a species than the
  // transported auxiliary field supplied. Limit only the correction from
  // the physical mean towards the unbounded, backfilled moment. The
  // fixed-pressure case retains its common interpolation fraction.
  double partial=0., missing=0., unfilled[8]{};
  bool center(int p,const Cell::Scalar& incoming,const Cell::Scalar& raw,
              Cell::Scalar& aux,Cell::Ensemble& fields,
              const ReactingModel& model,const float* temperature) {
    const auto& weight=gas.weight();
    const double mass=double(carrier_rho[p])*volume[p];
    Cell::Scalar target=raw;
    double fraction=1.,rest=0.;
    double avg[8]{};
    for (int j=0;j<8;++j) {
      if (!std::isfinite(raw[j])) return false;
      for (const auto& field:fields) avg[j]+=.25*double(field[j]);
      if (j!=7) avg[j]=std::max(0.,avg[j]);
      if (j==7 || j==id.n2) continue;
      rest+=raw[j]*weight[j];
      if (raw[j]<0.f) {
        missing-=mass*raw[j]*weight[j];
        fraction=std::min(fraction,avg[j]/(avg[j]-raw[j]));
      }
    }
    target[id.n2]=float((1.-rest)/weight[id.n2]);
    if (rest>1.) {
      const double inert=std::max(0.,avg[id.n2]*weight[id.n2]);
      missing+=mass*(rest-1.);
      fraction=std::min(fraction,inert/(inert+(rest-1.)));
    }
    if (fraction<1.) {
      ++partial;
      if (model.acoustic) {
        if (!id.feasible(incoming,weight,target)) return false;
        aux=target;
      } else {
        for (int j=0;j<8;++j) {
          const double x=(1.-fraction)*avg[j]+fraction*target[j];
          target[j]=float(j==7 ? x : std::max(0.,x));
        }
      }
      for (int j=0;j<8;++j) {
        unfilled[j]+=mass*std::abs(double(target[j])-raw[j])*(j==7 ? 1. : weight[j]);
      }
    }
    measure(p,target,fields,false);
    if (odd) {
      // Temperature and fold still contain the pre-transport states.
      // The rotation has zero mean, so the feasible target is unchanged.
      std::array<std::array<double,8>,4> g,u;
      bool active=false;
      for (int i=0;i<4;++i)
        for (int j=0;j<8;++j) {
          u[i][j]=odd[p+(8*i+j)*stride];
          active|=u[i][j]!=0.;
        }
      if (active) {
        for (int i=0;i<4;++i)
          if (!spray_pdf::volume_gradient(model.thermal,start+p+8*i*stride,stride,
                                         temperature[i+1],g[i])) return false;
        const double tr=spray_pdf::balance_volume(spray_pdf::contrasts(g),
                                                  spray_pdf::contrasts(u),fields);
        const double rate=-.25*tr*model.thermal.gas_constant/model.reference_pressure
                           *mass*carrier_rho[p]/model.reactor.dt;
        response[0]+=tr!=0.;
        response[1]+=rate;
        response[2]+=std::abs(rate);
      }
    }
    if (!match_moment(target,fields,weight,id.n2)) return false;
    measure(p,target,fields,true);
    return true;
  }

  bool react(int p,bool eligible,const ReactingFields& s,const ReactingModel& model,
             ReactingWork& work,std::array<double,8>& source) {
    Cell::Scalar aux;
    Cell::Ensemble physical;
    s.load(p,aux,physical);
    const bool fluid=s.flag[p]==1;
    if (fluid) {
      id.bound(aux,gas.weight(),small);
      for (auto& y:physical) id.bound(y,gas.weight(),small);
    }
    work.defect=std::max(work.defect,Cell::close(physical,gas.weight(),id.n2));
    const auto incoming=aux;
    if (!chemistry(p,fluid,eligible,s,model,work,source,aux,physical)) return false;
    const auto raw=aux;
    if (fluid) {
      id.bound(aux,gas.weight(),small);
      for (auto& y:physical) id.bound(y,gas.weight(),small);
    }
    Cell::close(physical,gas.weight(),id.n2);
    // Retain the actual individual reactor rates, heat and activation mask.
    if (fluid && !center(p,incoming,raw,aux,physical,model,s.temperature+5*p)) return false;
    for (int j=0;j<8;++j) {
      s.scalar[j][p]=aux[j];
      for (int i=0;i<4;++i) s.scalar[8*(i+1)+j][p]=physical[i][j];
    }
    return true;
  }

  // COAST bounds all fields again after the patch and partition copies,
  // before computing moments. Include the first layer on each side.
  void sync(int p,const ReactingFields& s) const {
    if (s.flag[p]!=1) return;
    Cell::Scalar field{};
    for (int i=0;i<5;++i) {
      for (int j=0;j<7;++j) field[j]=s.scalar[8*i+j][p];
      id.bound(field,gas.weight(),small);
      for (int j=0;j<7;++j) s.scalar[8*i+j][p]=field[j];
    }
  }

  void report(CoastBlock& a,ReactingWork& w) {
    MPI_Allreduce(MPI_IN_PLACE,budget,8,MPI_DOUBLE,MPI_SUM,a.comm);
    MPI_Allreduce(MPI_IN_PLACE,error,2,MPI_FLOAT,MPI_MAX,a.comm);
    if (odd) {
      MPI_Allreduce(MPI_IN_PLACE,response,3,MPI_DOUBLE,MPI_SUM,a.comm);
      if (!a.rank) std::printf("SPRAY_VOLUME rotated=%.0f linear_kg_s=%.12g L1_kg_s=%.12g\n",
                               response[0],response[1],response[2]);
    }
    double bound[]={partial,missing};
    MPI_Allreduce(MPI_IN_PLACE,bound,2,MPI_DOUBLE,MPI_SUM,a.comm);
    MPI_Allreduce(MPI_IN_PLACE,unfilled,8,MPI_DOUBLE,MPI_SUM,a.comm);
    if (!a.rank) {
      std::printf("PDF TARGET constraint=%s\n",a.acoustic ? "elements" : "fraction");
      std::printf("PDF CORRECTION partial=%.0f deficit_kg=%.12g unfilled_Y_kg=",bound[0],bound[1]);
      for (int j=0;j<7;++j) std::printf("%s%.12g",j ? "," : "",unfilled[j]);
      std::printf(" unfilled_h_J=%.12g\n",unfilled[7]);
    }
    if (!a.rank) std::printf("PDF MOMENT method=bounded_commit target=feasible "
        "Y_L1_kg=%.12g h_L1_J=%.12g var_Y_kg=%.12g var_h_J2_kg=%.12g "
        "end_Y_L1_kg=%.12g end_h_L1_J=%.12g end_var_Y_kg=%.12g end_var_h_J2_kg=%.12g "
        "peak_Y=%.9g peak_h_J_kg=%.9g\n",budget[0],budget[1],budget[2],budget[3],
        budget[4],budget[5],budget[6],budget[7],double(error[0]),double(error[1]));
    w.delta_t=a.maximum(w.delta_t);
    w.relative_rho=a.maximum(w.relative_rho);
    if (!a.rank) std::printf("COAST REACTOR THERMO REFRESH first_field=0 max_dT_K=%.9g max_relative_drho=%.9g\n",
                             double(w.delta_t),double(w.relative_rho));
  }
};
}  // namespace

bool advance_kerosene(CoastBlock& a,const CoastKerosene& gas,const CoastSprayState& spray,
                      ReactingWork& work,std::vector<PdfResult>* results,CoastCpu* cpu) {
  const PdfLayout box{a.nx,a.ny,a.nz};
  const auto cells=std::size_t(box.compact());
  // The imported archive lacks all filter history. Never silently rebuild
  // one component of an already active dynamic mixing state.
  const bool active=a.has("kappa");
  const bool complete=active==a.has("tcr_cd") && active==a.has("tcr_beta") &&
      active==a.has("age_tcr") && active==a.has("mean_tcr") && active==a.has("last_channel");
  const bool valid=complete && spray.history.spray_step>0 && spray.mass_kg_s.size()==cells &&
      spray.heat_w.size()==cells && a.pdf.fields==4 && a.pdf.names==gas.plan().names &&
      !a.archive_absolute && !a.scheme_d;
  if (a.minimum(valid ? 1.f : 0.f)<1.f) return false;
  ReactingModel model{};
  model.thermal=a.acoustic ? a.acoustic_gas : gas.recovery<4>();
  model.reference_pressure=*a.d("pressr");
  model.compressible=false;
  model.acoustic=a.acoustic;
  model.reactor.dt=a.dt;
  model.solver={dvode_,0.,{},0};
  model.solver.absolute.fill(1.e-10);
  // A newly imported physical archive has no dynamic-filter history.
  // All three initial test-filter channels are 8 and every kappa is 1,
  // so the implicit coefficient is shared by all species and enthalpy.
  model.mixing={8.f,comb::PdfMath::vector};
  model.epsilon=*a.f("uround");
  Stage stage(a,gas,spray);
  return advance_reacting(a,model,work,results,cpu,&stage);
}

// The scalar equations used the incoming mass flux. Transport only the
// difference to the last sweep's flux, after the individual reactors
// have finished. In specific variables the outflow cancels against the
// inventory change. Across an internal face both owners use one donor.
bool transport_moment(CoastBlock& a,const float* const* incoming,double* shift) {
  const auto g=flow_grid(a);
  const int n=a.n;
  const float* current[]={a.f("gi"),a.f("gj"),a.f("gk")};
  const auto* storage=a.d("storage_trial");
  auto* mean=a.f("fsc");
  const auto* first=a.f("f")+a.pdf.flow*n;
  // Momentum uses only the leading slots of fbar. Keep all donors and
  // physical fields immutable until the pressure solve has converged.
  auto* staged=a.f("fbar")+a.pdf.flow*n;
  const Species id(a.pdf);
  Cell::Moles weight;
  std::copy_n(a.d("wm"),7,weight.begin());
  bool valid=true;
  double peak=0.,change=0.;
  flow_each(a,[&](int p,const CorrectionGrid::Marks& mark,const auto&){
    if(g.flag[p]!=1)return;
    const double m=storage[p]*g.volume[p];
    if(!(m>0.)){valid=false;return;}
    double delta[8]{},sum=0.;
    for(int d=0;d<3;++d){
      const int s=g.stride[d];
      for(int b=0;b<2;++b){
        const int face=p+b*s, q=p+(2*b-1)*s, label=mark[2*d+b];
        if(label!=-1 && (label!=-100 || g.flag[q]!=1))continue;
        const double dm=(2*b-1)*(double(incoming[d][face])-current[d][face]);
        if(dm<=0.)continue;
        const double fraction=a.dt*dm/m;
        sum+=fraction;
        for(int j=0;j<8;++j){
          const double donor=label==-1 ? first[j*n+q] : mean[8*q+j];
          delta[j]+=fraction*(donor-mean[8*p+j]);
        }
      }
    }
    peak=std::max(peak,sum);
    if(!(sum<=1.)){valid=false;return;}
    shift[p]=delta[7];
    if(sum==0.){
      for(int k=0;k<40;++k)staged[p+k*n]=first[p+k*n];
      return;
    }
    Cell::Ensemble fields{};
    Cell::Scalar target{};
    for(int j=0;j<8;++j){
      const double t=mean[p*8+j]+delta[j];
      target[j]=float(j==7?t:std::max(0.,t));
      for(int i=0;i<4;++i)fields[i][j]=first[p+(8*(i+1)+j)*n];
    }
    if(!match_moment(target,fields,weight,id.n2,false)){valid=false;return;}
    for(int j=0;j<8;++j)staged[p+j*n]=target[j];
    for(int i=0;i<4;++i)for(int j=0;j<7;++j)
      staged[p+(8*(i+1)+j)*n]=fields[i][j];
    change+=m*std::abs(delta[7]);
  });
  const double cfl=a.maximum(float(peak));
  if(!a.minimum(valid?1.f:0.f)){
    if(!a.rank)std::fprintf(stderr,"Invalid scalar flux correction, peak CFL %.9g\n",cfl);
    return false;
  }
  change=a.sum(float(change));
  if(!a.rank)std::printf("MOMENT correction=donor cfl=%.9g h_L1_J=%.12g\n",cfl,change);

  return true;
}

bool commit_moment(CoastBlock& a,const double* shift){
  const auto g=flow_grid(a);
  const int n=a.n;
  auto* mean=a.f("fsc");
  auto* var=a.f("fsc2");
  auto* total=a.f("sumn");
  auto* f=a.f("f");
  auto* first=f+a.pdf.flow*n;
  const auto* staged=a.f("fbar")+a.pdf.flow*n;
  auto* extra=a.d("acoustic_h");
  const Species id(a.pdf);
  const ReactingStreams streams{*a.f("f_c1"),*a.f("f_h1"),*a.f("f_o2")};
  a.each([&](int p,int,int,int){
    if(g.flag[p]!=1)return;
    for(int j=0;j<8;++j)first[p+j*n]=staged[p+j*n];
    for(int i=0;i<4;++i){
      const int off=p+8*(i+1)*n;
      for(int j=0;j<7;++j)first[off+j*n]=staged[off+j*n];
      double& tail=extra[4*p+i];
      auto& value=first[off+7*n];
      const double h=double(value)+tail+shift[p];
      value=float(h);
      tail=h-value;
    }
  });

  // Commit the halo only once, regardless of the number of pressure trials.
  auto bc=predictor_boundary(a);
  auto& comm=a.linear();
  for(int i=0;i<5;++i){
    float* block[8];
    for(int j=0;j<8;++j)block[j]=first+(8*i+j)*n;
    bc.faces([&](int,int,int p,int q,int label){
      if(label==-2||label==-5)for(auto* x:block)x[q]=x[p];
    });
    comm.exchange(block,8,2,2);
    for(auto* x:block)bc.edges(x);
  }
  bc.box.each(1,[&](const int*,int p,int){
    if(g.flag[p]!=1)return;
    Cell::Ensemble fields{};
    for(int i=0;i<4;++i)for(int j=0;j<8;++j)fields[i][j]=first[p+(8*(i+1)+j)*n];
    const auto values=Cell::Recovery::moment(fields);
    float s=0.f;
    for(int j=0;j<8;++j){
      mean[p*8+j]=values[j];
      if(j<7)s+=values[j];
      float square=0.f;
      for(const auto& row:fields)square+=row[j]*row[j];
      var[p*8+j]=std::max(0.f,.25f*square-values[j]*values[j]);
    }
    total[p]=s;
    f[4*n+p]=id.fraction(mean+8*p,streams);
  });
  float* send[16];
  for(int j=0;j<8;++j){send[j]=mean+j;send[j+8]=var+j;}
  comm.exchange(send,16,2,2,false,8);
  return true;
}

bool viscosity_kerosene(CoastBlock& a,const CoastKerosene& gas) {
  // Perry critical data in kinetic order. Kerosene has its own vapor law.
  constexpr float tc[]={33.3f,647.15f,133.f,304.2f,154.4f,126.2f};
  constexpr float pc[]={12.8f,218.4f,34.5f,72.9f,49.7f,33.5f};
  const auto& weight=gas.weight();
  const auto& order=gas.plan().order;
  float scale[7]{},factor[7][7],ratio[7][7];
  for (int i=0;i<7;++i) {
    const int k=order[i];
    if (i!=gas.vapor())
      scale[i]=std::pow(tc[k],1.f/6.f)/(std::sqrt(float(weight[i]))*std::pow(pc[k],2.f/3.f));
    for (int j=0;j<7;++j) {
      factor[i][j]=(1.f/std::sqrt(8.f))*(1.f/std::sqrt(1.f+float(weight[i]/weight[j])));
      ratio[i][j]=std::pow(float(weight[j]/weight[i]),.25f);
    }
  }
  const auto* temperature=a.f("temp");
  const auto* mean=a.f("fsc");
  auto* viscosity=buffer<float>(a,"visc",a.n);
  bool valid=true;
  a.each([&](int p,int,int,int) {
    const float t=temperature[p];
    const auto* x=mean+8*p;
    float total=0.f,mu[7],fraction[7];
    for (int i=0;i<7;++i) total+=x[i];
    if (!(total>0 && t>0)) { valid=false; return; }
    for (int i=0;i<7;++i) {
      fraction[i]=x[i]/total;
      if (i==gas.vapor()) mu[i]=float(kerosene_vapor_viscosity(t));
      else {
        const float u=t/tc[order[i]];
        const float v=4.610f*std::pow(u,.618f)-2.04f*std::exp(-.449f*u)
                      +1.94f*std::exp(-4.058f*u)+.1f;
        mu[i]=(v/scale[i])*1.e-7f;
      }
      if (!(mu[i]>0)) { valid=false; return; }
    }
    float sum=0.f;
    for (int i=0;i<7;++i) {
      float den=0.f;
      for (int j=0;j<7;++j) {
        const float r=1.f+std::sqrt(mu[i]/mu[j])*ratio[i][j];
        den+=fraction[j]*(factor[i][j]*(r*r));
      }
      sum+=(fraction[i]*mu[i])/den;
    }
    viscosity[p]=sum;
    valid=valid && sum>0 && std::isfinite(sum);
  });
  if (a.minimum(valid ? 1.f : 0.f)<1.f) return false;
  a.exchange(viscosity,1);
  return true;
}

bool recover_kerosene(CoastBlock& a,const CoastKerosene& gas,double pressure_pa) {
  const PdfLayout box{a.nx,a.ny,a.nz};
  const int n=a.n;
  if (a.minimum(n==box.cells() && a.pdf.fields==4 && a.pdf.names==gas.plan().names &&
                !a.archive_absolute && !a.scheme_d && pressure_pa>0 ? 1.f : 0.f)<1.f) return false;
  const auto model=gas.recovery<4>(a.acoustic);
  const Species id(gas);
  const auto& w=gas.weight();
  *buffer<double>(a,"pressr",1)=pressure_pa;
  std::copy_n(w.begin(),7,buffer<double>(a,"wm",8));
  std::copy_n(gas.formation().begin(),7,buffer<double>(a,"enth_fg",8));
  const ReactingStreams streams{float(12./w[id.fuel]),float(23./w[id.fuel]),
      float(2./(w[id.o2]+w[id.n2]/oxygen_ratio))};
  *buffer<int>(a,"bilger_format",1)=1;
  *buffer<float>(a,"f_c1",1)=streams.carbon;
  *buffer<float>(a,"f_h1",1)=streams.hydrogen;
  *buffer<float>(a,"f_o2",1)=streams.oxygen;
  auto* f=a.f("f");
  const auto* flags=a.i("imbflag");
  auto* temp=buffer<float>(a,"temp",n);
  auto* rho=buffer<float>(a,"rho",n);
  auto* density=buffer<float>(a,"field_density",5*n);
  auto* temperature=buffer<float>(a,"field_temperature",5*n);
  auto* mean=buffer<float>(a,"fsc",8*n);
  auto* square=buffer<float>(a,"fsc2",8*n);
  auto* total=buffer<float>(a,"sumn",n);
  for (auto key:{"dpdt","drhodt","drhodp","heat_fg"})
    std::fill_n(buffer<float>(a,key,n),n,0.f);
  std::fill_n(buffer<float>(a,"field_hdot",5*n),5*n,0.f);
  std::fill_n(buffer<float>(a,"prev_rdot",8*n),8*n,0.f);
  std::fill_n(buffer<double>(a,"rdot",8*n),8*n,0.);
  bool valid=true;
  box.each(1,[&](const int*,int p,int) {
    Cell::Scalar aux{};
    Cell::Ensemble physical;
    for (int i=0;i<4;++i)
      for (int j=0;j<8;++j) physical[i][j]=f[(a.pdf.first_physical()+8*i+j)*n+p];
    // The archive boundary synchronization ends with the same species
    // mass correction. Field zero is not present in a physical archive.
    if (flags[p]==1) for (int i=0;i<4;++i) {
      id.bound(physical[i],w,a.small);
      for (int j=0;j<7;++j) f[(a.pdf.first_physical()+8*i+j)*n+p]=physical[i][j];
    }
    Cell::Thermal state{};
    if (!Cell::refresh(model,aux,physical,pressure_pa,pressure_pa,flags[p]==1,state,false)) {
      valid=false;
      return;
    }
    temp[p]=state.carrier.temperature;
    rho[p]=state.carrier.density;
    for (int i=1;i<=4;++i) {
      density[p*5+i]=state.density[i];
      temperature[p*5+i]=state.temperature[i];
      if (state.limited) f[(a.pdf.flow+i*8+7)*n+p]=physical[i-1][7];
    }
    float sum=0.f;
    for (int j=0;j<8;++j) {
      const float value=state.carrier.mean[j];
      mean[p*8+j]=value;
      if (j<7) sum+=value;
      float moment=0.f;
      for (const auto& x:physical) moment+=x[j]*x[j];
      square[p*8+j]=std::max(0.f,.25f*moment-value*value);
    }
    total[p]=sum;
    f[4*n+p]=id.fraction(mean+8*p,streams);
  });
  if (a.minimum(valid ? 1.f : 0.f)<1.f) return false;
  float* thermal[]={rho,temp};
  a.linear().exchange(thermal,2,2,1);
  std::copy_n(rho,n,buffer<float>(a,"rhold",n));
  std::copy_n(rho,n,buffer<float>(a,"rhobar",n));
  float* moments[16];
  for (int j=0;j<8;++j) { moments[j]=mean+j; moments[8+j]=square+j; }
  a.linear().exchange(moments,16,2,2,false,8);
  return viscosity_kerosene(a,gas);
}

}  // namespace hundun::detail
#endif
