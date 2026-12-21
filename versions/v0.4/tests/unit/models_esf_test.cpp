// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09
#include "comb_mixing_detail.hpp"
#include "chem_reactor_detail.hpp"
#include "chem_vode_detail.hpp"
#include "physics_pdf_recovery_detail.hpp"
#include "physics_pdf_state_detail.hpp"
#include "solver_coupling_detail.hpp"
#include "solver_pdf_linear_detail.hpp"
#include "solver_pdf_reference_detail.hpp"
#include "solver_pdf_transport_detail.hpp"
#include "models_esf_detail.hpp"
#include <cmath>
#include <iostream>
#include <limits>
using namespace hundun::v04;
bool near(double actual, double expected, double absolute = 1e-14,
          double relative = 1e-13) {
  return std::isfinite(actual) && std::isfinite(expected) &&
         std::abs(actual - expected) <=
             absolute + relative * std::abs(expected);
}
bool registered_iem() {
  ReactionSpec spec;
  spec.mode = ReactionMode::esf_tpdf;
  spec.esf.emplace();
  spec.esf->fields = 4;
  const auto model = comb::kIem.bind(spec);
  if (!model || model->cd != 2 || comb::kIem.id != 1) return false;
  const auto matrix = model->transport(comb::PdfMath::vector);
  if (matrix.cd != 2.f || matrix.supported() != comb::pdf_vector_math) return false;

  // One implicit source update, V = rho = dt = mu + mu_t = 1 in SI.
  // Each fluctuation halves, preserving both species means and mean h.
  constexpr std::array<double,3> mean{.5,.5,1.};
  std::array<double,3> sum{}, before{}, after{};
  for (double y : {.125,.375,.625,.875}) {
    std::array<double,3> q{y,1-y,8*y-3};
    for (std::size_t c=0; c<q.size(); ++c) {
      esf::detail::IemSource source;
      if (model->source(1,.25,.75,mean[c],source) != portable::Status::success)
        return false;
      before[c] += (q[c]-mean[c])*(q[c]-mean[c]);
      q[c] = (q[c]+source.explicit_source_density)/(1+source.implicit_sink_density);
      after[c] += (q[c]-mean[c])*(q[c]-mean[c]);
      sum[c] += q[c];
    }
    if (!near(q[0]+q[1],1)) return false;
  }
  for (std::size_t c=0; c<mean.size(); ++c)
    if (!near(sum[c]/4,mean[c]) || !near(after[c],before[c]/4)) return false;

  spec.mixing_c_z = .5;
  const auto stronger = comb::kIem.bind(spec);
  if (!stronger || stronger->cd != 4) return false;
  spec.esf->tcr.mode = TcrMode::shadow;
  if (comb::kIem.bind(spec)) return false;
  spec.esf->tcr.mode = TcrMode::experimental;
  return !comb::kIem.bind(spec);
}

namespace {
// Four nonuniform rows in x. Single-cell periodic y and z exercise all
// seven stencil entries, with zero Dirichlet corrections at either x face.
constexpr int count = 4, pitch = count+2, plane = 3*pitch;
constexpr int first = plane+pitch+1;
struct LocalPdf {
  unsigned sums{}, maxima{}, halos{};
  float sum(float value) { ++sums; return value; }
  float maximum(float value) { ++maxima; return value; }
  void exchange(float* v) {
    ++halos;
    for (int i=first; i<first+count; ++i) {
      v[i-pitch] = v[i+pitch] = v[i];
      v[i-plane] = v[i+plane] = v[i];
    }
  }
};
} // namespace

bool pdf_linear_test() {
  using namespace hundun::v04::detail;
  constexpr std::array<float,count> answer{.5f,1.25f,-.75f,1.5f};
  std::array<PdfRow,3*plane> a{};
  std::array<float,3*plane> x{};
  float initial = 0;
  for (int j=0; j<count; ++j) {
    auto& row = a[first+j];
    row = {5.f+.5f*j, .5f+.125f*j, 1.f-.125f*j, .125f, .25f, .375f, .5f, 0.f};
    row.rhs = (row.center-1.25f)*answer[j];
    if (j) row.rhs -= row.xm*answer[j-1];
    if (j+1<count) row.rhs -= row.xp*answer[j+1];
    initial = std::max(initial,std::abs(row.rhs));
  }
  LocalPdf comm;
  auto result = solve_pdf(a.data(),x.data(),count,1,1,2.f,1.e-6f,20,1.e-30f,comm);
  if (!result.valid || result.initial != initial || result.error > 1.e-6f ||
      result.iterations < 2 || comm.sums != 4*result.iterations ||
      comm.halos != 2*result.iterations || comm.maxima != 2+result.iterations) return false;
  for (int j=0; j<count; ++j)
    if (std::abs(x[first+j]-answer[j]) > 2.e-6f) return false;
  for (int j=0; j<count; ++j) x[first+j] = answer[j];
  comm.exchange(x.data());
  const unsigned before = comm.halos;
  result = solve_pdf(a.data(),x.data(),count,1,1,2.f,1.e-6f,20,1.e-30f,comm);
  if (!result.valid || result.iterations || result.initial || result.error ||
      comm.halos != before) return false;
  x.fill(0.f);
  const auto capped = solve_pdf(a.data(),x.data(),count,1,1,2.f,1.e-6f,1,1.e-30f,comm);
  if (capped.valid || capped.iterations != 1 || !(capped.error > 1.e-6f)) return false;
  x.fill(0.f);
  const auto auxiliary = solve_pdf(a.data(),x.data(),count,1,1,2.f,1.e-6f,1,1.e-30f,comm,true);
  return auxiliary.valid && auxiliary.iterations == 1 &&
         auxiliary.error == std::min(initial/2.f,capped.error);
}

bool pdf_group_test() {
  using namespace hundun::v04::detail;
  // A converged first component cannot seed DILU. A later converged
  // component must leave an already built factor available to its peers.
  PdfWorkspace work;
  LocalPdf comm;
  std::array<PdfRow,3*plane> rows{};
  std::array<float,3*plane> x{};
  auto diagonal = [&](float pivot,float rhs,float answer,unsigned checks) {
    for (int q=first; q<first+count; ++q) {
      rows[q].center=pivot;
      rows[q].rhs=rhs;
    }
    const unsigned before=comm.maxima;
    const auto r=kBicgstab.solve(rows.data(),x.data(),count,1,1,1.f,1.e-6f,4,
                                 1.e-30f,comm,false,&work);
    if (!r.valid || comm.maxima-before!=checks+r.iterations) return false;
    for (int q=first; q<first+count; ++q)
      if (x[q]!=answer) return false;
    return true;
  };
  if (!diagonal(2,0,0,1) || work.factored() ||
      !diagonal(2,4,2,2) || !work.factored() ||
      !diagonal(2,4,2,1) || !work.factored() ||
      !diagonal(2,-6,-3,1)) return false;
  work.reset();
  if (work.factored() || !diagonal(4,4,1,2) || !work.factored()) return false;

  // Compare the same two sweeps with a general patch callback and with
  // the fixed IEM patch table. Keep both incoming halo layers in the check.
  constexpr int side=3, span=side+4, cells=span*span*span, slots=40;
  const PdfLayout box{side,side,side};
  float one[cells], zero[cells]{}, half[cells], metric[cells], cross[cells];
  float xyz[3][cells], fluid[cells];
  int marker[cells]{};
  unsigned char inlet[cells]{};
  box.each(2,[&](const int* pos,int p,int) {
    one[p]=fluid[p]=1.f;
    half[p]=.5f;
    metric[p]=.70f;
    cross[p]=.03125f;
    for (int d=0; d<3; ++d) xyz[d][p]=float(pos[d]);
  });
  fluid[box.cell(1,0,0)]=0.f;
  inlet[box.cell(1,1,1)]=1;
  PdfGrid g{{side,side,side},{},one,one,one,zero,fluid,marker,inlet,one,
            {one,one,one},{one,one,one}};
  for (int d=0; d<3; ++d) {
    g.axis[d]={half,zero,xyz[d],{zero,zero,zero}};
    g.axis[d].metric[d]=metric;
  }
  g.axis[0].metric[1]=cross;
  const PdfTime time{.125f,1.e-30f,std::numeric_limits<float>::epsilon(),{2.f}};
  PdfPatches patches{{span,span,span},{},{},6+slots};
  int marks[6][span*span];
  float prescribed[span*span*(6+slots)]{};
  for (int d=0; d<6; ++d) {
    for (int& mark : marks[d]) mark=d==0 ? -1 : d==1 ? -6 : -5;
    patches.marker[d]=marks[d];
    patches.data[d]=prescribed;
  }
  using Values = std::array<std::array<float,cells>,slots>;
  Values plain{}, history{}, noise{};
  for (int j=0; j<slots; ++j) {
    for (int i=0; i<span*span; ++i) prescribed[i*(6+slots)+6+j]=.0625f*(j+1);
    for (int p=0; p<cells; ++p) {
      plain[j][p]=.03125f*(p%11+j);
      history[j][p]=.0625f*(1+j+p%7);
      noise[j][p]=.015625f*(j-20);
    }
  }
  auto grouped=plain;
  struct Local : LocalPdf {
    int batches{}, channels{};
    void exchange(float*) { ++halos; }
    void exchange(float* const*, int n, int halo, int depth) {
      ++batches;
      channels+=halo==2 && depth==1 ? n : -100;
    }
  } single, batch;
  auto run = [&](Values& value,auto patch,Local& link,long long& iterations) {
    std::vector<PdfScalar> scalars;
    for (int j=0; j<slots; ++j)
      scalars.push_back({value[j].data(),history[j].data(),noise[j].data(),1.f,1.e-5f,20});
    long long solves=0;
    return advance_pdf(SolverMode::coast,g,time,4,7,scalars,patch,link,
                       PdfCounts{{},solves,iterations}) && solves==80;
  };
  const auto separate=[&](int d,int u,int v,int j) { return patches(d,u,v,j); };
  long long a=0,b=0;
  return run(plain,separate,single,a) && run(grouped,patches,batch,b) &&
         a>0 && a==b && plain==grouped && single.halos==batch.halos+40 &&
         batch.batches==11 && batch.channels==31 && batch.maxima<single.maxima;
}

bool pdf_transport_test() {
  using namespace hundun::v04::detail;
  const PdfTime time{1.f,1.e-30f,std::numeric_limits<float>::epsilon(),{2.f}};
  // Only the last component has a local extremum. It sets the shared limiter.
  const PdfFace face{.25f,8.f,2.f,1.f,1.f,1.f,1.f,.125f,.25f};
  auto q=[](int c,int i) { return float(c==7 && i==-1 ? 1 : i); };
  if (pdf_face(face,7,time.small,time.epsilon,q)!=.21875f ||
      pdf_face(face,8,time.small,time.epsilon,q)!=3.f) return false;

  // One cell with two halo layers. Unit time and IEM coefficients; the
  // retained pressure outlet has unit conductance and fixed ghost values.
  const PdfLayout box{1,1,1};
  const int p=box.cell(0,0,0);
  float one[125], zero[125]{}, half[125], metric[125], xyz[3][125], fluid[125];
  int marker[125]{};
  unsigned char inlet[125]{};
  box.each(2,[&](const int* pos,int i,int) {
    fluid[i]=one[i]=1.f; half[i]=.5f; metric[i]=.70f;
    for (int d=0; d<3; ++d) xyz[d][i]=float(pos[d]);
  });
  PdfGrid g{{1,1,1},{},one,one,one,zero,fluid,marker,inlet,one,
            {one,one,one},{one,one,one}};
  for (int d=0; d<3; ++d) {
    g.axis[d]={half,zero,xyz[d],{zero,zero,zero}};
    g.axis[d].metric[d]=metric;
  }
  if (g.work(p,2.f)!=6.f) return false;
  fluid[p-1]=0.f;
  if (g.work(p,2.f)!=2.f) return false; // Both pressure terms are masked.
  fluid[p-1]=1.f;
  const float past[]={.25f,-8.f,.25f,-2.f,1.f,-5.f};
  float history[6][125]{}, value[6][125]{};
  std::vector<PdfScalar> scalars;
  for (int c=0; c<6; ++c) {
    history[c][p]=past[c];
    value[c][p+1]=c%2 ? 0.f : .75f;
    scalars.push_back({value[c],history[c],zero,1.f,1.e-6f,4});
  }
  struct Local : LocalPdf { void exchange(float*) { ++halos; } } comm;
  auto patch=[](int face,int,int,int) { return PdfBoundary{face==1 ? -6 : -5}; };
  if (advance_pdf(SolverMode::strict,g,time,2,1,scalars,patch,comm) || comm.halos)
    return false;
  struct Trace : PdfRowTrace {
    int* checked;
    float link;
    void row(int,int,float,const PdfRow&,const PdfRow& a,const PdfRow&) {
      if (a.center==link && a.xp==link && (link || a.rhs==0.f)) ++*checked;
    }
  };
  // Both passes use the same history. Physical fields relax to the solved
  // auxiliary species and h. An immersed inlet clears only the spatial row.
  const float expected[][6]={{.5f,-2.f,.5f,0.f,.75f,-1.f},
                             {.25f,-8.f,.25f,-5.f,.625f,-6.5f}};
  for (int owner=0; owner<2; ++owner) {
    inlet[p]=static_cast<unsigned char>(owner);
    int checked=0;
    if (!advance_pdf(SolverMode::coast,g,time,2,1,scalars,patch,comm,
                     Trace{{},&checked,1.f-owner}) || checked!=12) return false;
    for (int c=0; c<6; ++c)
      if (!near(value[c][p],expected[owner][c],1.e-6) || history[c][p]!=past[c])
        return false;
  }
  return true;
}

bool pdf_inputs() {
  using namespace hundun::v04::detail;
  using Model = PdfRecovery<2,2>;
  Model model{};
  model.gas_constant=1.;
  model.minimum_temperature=200.;
  for (auto& row : model.table) {
    row.split=400.;
    row.low={1.,0.,0.,0.,0.,-500.};
    row.high=row.low;
  }
  Model::Ensemble input{{{.5f,.5f,-200.f},{-.25f,1.f,100.f}}};
  Model::Carrier material;
  if (!model.recover(input,600.,material) || material.density!=4.f/3.f ||
      material.temperature!=500.f || material.mean!=Model::Scalar{.125f,.75f,-50.f})
    return false;
  Model::Scalar current{1.f,0.f,-40.f}, history{};
  PdfScale scale{1.e-30f};
  scale.add(2.f,current[2]);
  model.reset_auxiliary(material.mean,current,history);
  if (scale.finish(.5f)!=160.f || current!=material.mean || history!=current)
    return false;
  std::array<double,2> weights{1.,2.};
  if (close_pdf(current,weights,1)!=.625f ||
      current!=Model::Scalar{.125f,.4375f,-50.f}) return false;
  unsigned calls=0;
  return advance_pdf(std::size_t{4},std::size_t{7},[&](PdfEquation entry) {
    const unsigned slot=calls++;
    return entry.field==slot/16 && entry.sweep==slot/8%2 &&
           entry.component==slot%8 && entry.heat==(slot%8==7);
  }) && calls==80;
}

bool pdf_state_test() {
  using State = hundun::v04::detail::PdfState<2,4>;
  State::Recovery model{};
  model.gas_constant=1.;
  model.minimum_temperature=200.;
  for (auto& row : model.table) {
    row.split=1000.;
    row.low={1.,0.,0.,0.,0.,-1024.};
    row.high=row.low;
  }
  const State::Ensemble before{{{.5f,.5f,-512.f},{.5f,.5f,0.f},
                                {.5f,.5f,-512.f},{.5f,.5f,0.f}}};
  // The stored temperature activates the reactor. Inverting the freshly
  // transported enthalpy here would instead give 512 K.
  std::array<int,3*plane> flags;
  flags.fill(1);
  const bool eligible=State::allowed(flags.data(),first,pitch,plane);
  flags[first-plane]=0;
  const bool wall_eligible=State::allowed(flags.data(),first,pitch,plane);
  auto input=[&](float t,bool use) {
    return State::input(before[0],t,1.5f,1024.f,use,0);
  };
  const auto r=input(600.f,eligible);
  if (!r.active || r.moles!=State::Moles{.5,.5} || r.density!=1.5 ||
      r.temperature!=600. || r.pressure!=1024. || wall_eligible ||
      input(600.f,wall_eligible).active || input(2800.f,true).active) return false;

  // Carry the unclosed reaction increment into field zero. Only the
  // physical ensemble receives the second nitrogen balance.
  auto fields=before;
  fields[0]={.25f,.625f,-512.f};
  State::Scalar aux{.5625f,.46875f,1024.f};
  if (State::increment(aux,before,fields)!=State::Moles{-.0625,.03125} ||
      aux!=State::Scalar{.5f,.5f,1024.f} || State::close(fields,{1.,1.},1)!=.125f ||
      fields[0]!=State::Scalar{.25f,.75f,-512.f}) return false;
  State::Thermal out{};
  if (!State::refresh(model,aux,fields,1024.,2048.,true,out) || out.limited ||
      out.temperature!=std::array<float,5>{2048,512,1024,512,1024} ||
      out.density!=std::array<float,5>{.5f,2,1,2,1} ||
      out.carrier.mean!=State::Scalar{.4375f,.5625f,-256.f} ||
      out.carrier.temperature!=(4.f/3.f)*640.f ||
      out.carrier.density!=4.f/3.f || out.drhodp!=(4.f/3.f)/1024.f) return false;
  const auto h=State::history(out,1.f,.25f);
  if (h.rhobar!=.5f*(1.f+4.f/3.f) || h.rho!=.5f || h.drhodt!=-2.f)
    return false;

  // Only a failed inversion rewrites signed h. Its mean was saved earlier.
  fields[0][2]=-1000.f;
  if (!State::refresh(model,aux,fields,0.,1024.,true,out) || out.limited!=1 ||
      fields[0][2]!=-824.f || out.temperature[1]!=200.f ||
      out.density[1]!=1024.f/200.f || out.carrier.mean[2]!=-378.f) return false;
  return State::refresh(model,aux,fields,1024.,2048.,false,out) &&
         out.drhodp==0 && out.temperature[0]==300.f && out.temperature[4]==300.f;
}

bool momentum_scalar_test() {
  using namespace hundun::v04::detail;
  const PdfLayout box{1,1,1};
  const int p=box.cell(0,0,0);
  float zero[125]{}, one[125], half[125], rho[125], mid[125], xyz[3][125];
  float history[125], visc[125], gamma[125];
  unsigned char inlet[125]{};
  box.each(2,[&](const int* pos,int i,int) {
    one[i]=history[i]=visc[i]=1.f;
    half[i]=.5f;
    rho[i]=2.f;
    mid[i]=3.f;
    for (int d=0; d<3; ++d) xyz[d][i]=float(pos[d]);
  });
  history[p+1]=3.f;
  PdfGrid grid{{1,1,1},{},one,rho,visc,zero,one,nullptr,inlet,nullptr,
               {one,one,one},{one,zero,zero}};
  for (int d=0; d<3; ++d) {
    grid.axis[d]={half,zero,xyz[d],{zero,zero,zero}};
    grid.axis[d].metric[d]=one;
  }
  const MomentumState state{grid,{xyz[0],xyz[1],xyz[2]},{xyz[0],one,one},
    {history,one,one},{one,one,one},{zero,zero,zero},one,mid,
    .5f,1.e-30f,1.e-7f,false,false,0.f,1.f};
  auto patch=[](int face,int,int,int) {
    return face==0 ? PdfBoundary{-1,4.f,true} : PdfBoundary{};
  };
  auto exchange=[](float*) {};
  // u=x gives a unit derivative. The inlet halves the left viscosity,
  // so the transpose stress adds 1/2 to the pressure source of -1.
  bool checked=false;
  auto check=[&](int i,const PdfRow& diff,const PdfRow& source,const PdfRow& wall,
                 const PdfRow& row,float mu,MomentumState::Vector du) {
    checked=i==p && mu==1.f && du==MomentumState::Vector{1,0,0} &&
            diff.center==5.5f && diff.xm==.5f && source.rhs==-.5f &&
            wall.xm==0.f && wall.rhs==1.5f && row.xp==.5f &&
            row.center==8.75f && row.rhs==8.25f;
  };
  if (!state.assemble(SolverMode::coast,0,patch,exchange,check) || !checked) return false;

  // Scalar diffusivity is mu/0.70. The same spatial stencil has no
  // momentum source. An immersed inlet retains only the time term.
  grid.density=mid;
  std::fill_n(visc,125,.70f);
  for (int owner=0; owner<=1; ++owner) {
    inlet[p]=static_cast<unsigned char>(owner);
    checked=false;
    auto inspect=[&](int i,int,const PdfRow& diff,const PdfRow& wall,const PdfRow& row) {
      const float expected=owner ? 6.f : 8.75f;
      checked=i==p && diff.center==5.5f && wall.xm==0.f &&
              wall.rhs==(owner ? 0.f : 2.f) && row.center==expected && row.rhs==expected;
    };
    if (!assemble_scalar(SolverMode::coast,grid,.5f,gamma,one,history,
                         false,1.e-30f,1.e-7f,patch,exchange,inspect) || !checked) return false;
  }
  return pressure_rate(1.f,5.f,2.f,.5f,false)==1.f &&
         pressure_rate(1.f,5.f,2.f,.5f,true)==6.f;
}

bool pressure_projection_test() {
  using namespace hundun::v04::detail;
  // One owned cell, two halo layers. The increment is linear in x.
  constexpr int p=62;
  std::array<float,125> x{}, y{}, z{}, unit{}, zero{}, half{}, dt{}, rho{}, flux{};
  std::array<int,125> fluid{};
  for (int i=0; i<125; ++i) {
    x[i]=float(i%5);
    y[i]=float(i/5%5);
    z[i]=float(i/25);
  }
  unit.fill(1.f); half.fill(.5f); dt.fill(.25f); rho.fill(2.f); fluid.fill(1);
  flux[p]=1.f; flux[p+1]=3.f;
  using G=CorrectionGrid;
  const G::Views ones{unit.data(),unit.data(),unit.data()};
  const G::Views off{zero.data(),zero.data(),zero.data()};
  const G::Views mass{flux.data(),zero.data(),zero.data()};
  const G::Views sensitivity{half.data(),zero.data(),zero.data()};
  const G grid{{1,5,25},125,{half.data(),half.data(),half.data()},ones,
               {x.data(),y.data(),z.data()},fluid.data(),unit.data(),dt.data(),
               rho.data(),dt.data(),zero.data(),unit.data(),.25f,1.e-20f,1.e-7f,false};
  G::Marks marks{-1,-6,-100,-100,-100,-100};
  const auto face=grid.predict(0,p,grid.coordinate,off,ones,rho.data());
  if (face.mass!=1.f || face.sensitivity!=.125f) return false;
  auto row=grid.project(p,mass);
  if (row.center!=1.5f || row.rhs!=-2.f) return false;
  grid.compress(row,p,marks,sensitivity);
  if (row.center!=2.5f || row.xm!=.375f || row.xp!=.125f) return false;
  grid.external(row,p,marks,mass);
  if (row.center!=2.125f || row.xm!=0.f || row.xp!=.125f) return false;
  const auto update=grid.correct(p,x.data(),marks,ones,.5f);
  if (update.velocity!=G::Vector{.875f,1.f,1.f} || update.pressure!=3.f ||
      update.density!=2.25f || update.rate!=1.f ||
      grid.corrected_flux(0,p+1,-6,3.f,x.data())!=2.75f) return false;
  // Non-unit volume distinguishes the negative x coefficient from the
  // other five links when the pressure limiter contributes diffusion.
  auto limited=grid;
  limited.volume=rho.data();
  limited.limited=true;
  auto cut=limited.project(p,mass);
  limited.compress(cut,p,marks,sensitivity);
  if (cut.xm!=.3125f || cut.xp!=.125f || cut.center!=1.875f) return false;
  fluid[p+5]=0;
  const auto exit=grid.boundary({3.f,-0.f},1,p,-6,0.f);
  if (exit.mass!=3.f || std::signbit(exit.sensitivity)) return false;
  grid.immersed(row,p,marks);
  return row.yp==0.f && row.ym==.25f && row.center==1.875f;
}

bool predictor_test() {
  using namespace hundun::v04::detail;
  const PdfLayout box{1,1,1};
  const int p=box.cell(0,0,0);
  int fluid[125]{}, internal[25], inlet[25], outlet[25];
  float xyz[3][125], patch[125]{}, u[125]{}, v[125]{}, w[125]{}, z[125]{};
  box.each(2,[&](const int* pos,int i,int) {
    for (int d=0; d<3; ++d) xyz[d][i]=float(pos[d]);
  });
  std::fill_n(internal,25,-100);
  std::fill_n(inlet,25,-1);
  std::fill_n(outlet,25,-6);
  const PredictorBoundary bc{box,{xyz[0],xyz[1],xyz[2]},fluid,
    {internal,internal,inlet,outlet,internal,internal},{patch,patch,patch,patch,patch,patch},5};
  const PredictorBoundary::Velocity vel{u,v,w};
  fluid[p]=1;
  u[p]=3.f; v[p]=4.f; w[p+1]=1.f;
  patch[6*5+2]=2.f; patch[6*5+4]=.25f; z[p]=.5f;
  auto exchange=[](float*) {};
  // Only W refreshes all three outlet ghosts. The IBM mask keeps open
  // ghosts but clears the adjacent solid. Masking leaves halos alone.
  if (!bc.apply(1,v,vel,exchange) || v[p+5]!=0.f ||
      !bc.apply(2,w,vel,exchange) || w[p+1]!=0.f || w[p-5]!=2.f ||
      v[p+5]!=4.f || u[p+5]!=3.f) return false;
  v[p]=-4.f;
  if (!bc.apply(2,w,vel,exchange) || v[p+5]!=0.f || !std::signbit(v[p+5])) return false;
  mask_velocity(box,fluid,u,v,w);
  return bc.apply(4,z,vel,exchange) && z[p-5]==.25f && z[p+5]==.5f &&
         u[p]==3.f && v[p]==-4.f && v[p+5]==0.f && u[p+5]==3.f;
}

bool sweep_test() {
  using namespace hundun::v04::detail;
  constexpr int p=62;
  int fluid[125]{};
  float rho[125]{}, old[125]{}, mid[125]{}, v[3][125]{}, bar[3][125]{};
  fluid[p]=1; rho[p]=3; old[p]=1; v[0][p]=4;
  const CouplingState state{{1,1,1},fluid,rho,old,mid,
    {v[0],v[1],v[2]},{bar[0],bar[1],bar[2]},{old,old,old}};
  int sequence=0;
  auto predict=[&](int field) {
    sequence=10*sequence+field+1;
    if (field==0 && v[0][p]!=4) return false;
    return mid[p]==2 && bar[0][p]==2.5f;
  };
  auto project=[&] { return sequence==1235 && v[0][p]==4; };
  auto correct=[&] { rho[p]=5; v[0][p]=2; return true; };
  if (!state.advance(SolverMode::coast,predict,project,correct)) return false;

  if (v[0][p]!=2 || mid[p]!=3) return false;
  // One pressure cell with a non-unit volume, zero exterior increments.
  struct Local : LocalPdf { void exchange(float*) { ++halos; } } comm;
  PdfRow rows[27]{};
  float x[27]{}, volume[27]{};
  int mask[27]{};
  mask[13]=1; volume[13]=.5f; rows[13].center=4; rows[13].rhs=8;
  const auto r=solve_projection(SolverMode::coast,rows,x,volume,mask,1,1,1,
                                2.f,1.e-4f,5,1.e-30f,comm);
  return r.valid && r.initial==8 && r.error==0 && r.iterations==1 &&
         x[13]==2 && comm.sums==2 && comm.maxima==2 && comm.halos==1;
}

bool jl_reactor_test() {
  using namespace hundun::v04::detail;
  using State = PdfState<7,2>;
  // Unit weights and unit cgs density. Only CH4 + H2O -> CO + 3 H2
  // is enabled, giving an extent of 1/32 over the trial interval.
  JlReactor reactor{};
  reactor.dt = .5;
  reactor.mechanism.weight.fill(1.);
  for (auto& species : reactor.mechanism.species) species.weight = 1.;
  reactor.mechanism.reaction[1].a = 1.;
  reactor.formation[0] = 8.;
  JlVode solver{};
  solver.relative = 1.e-6;
  solver.absolute.fill(1.e-10);
  solver.max_steps = 8;
  // Drive the actual rate callback with one Euler step, without a DVODE library.
  solver.solve = [](JlVode::Rhs rhs, int* n, double* y, double* t, double* end,
                    int*, double*, double*, int*, int* status, int*, double*,
                    int*, int* iw, int*, void (*)(), int* method, double* r, int* i) {
    if (*n!=7 || *method!=22 || iw[5]!=8) return;
    double dy[7];
    rhs(n,t,y,dy,r,i);
    for (int j=0; j<7; ++j) y[j] += *end*dy[j];
    y[0] -= 0x1p-28;  // visible in heat release, lost in float field storage
    *t = *end;
    *status = 2;
    iw[10] = iw[11] = 1;
  };

  const State::Scalar initial{.25f,0,0,0,.25f,0,.5f,-32.f};
  State::Ensemble fields{initial,initial};
  auto aux = initial;
  std::array<double,8> source{};
  std::array<float,3> heat{9,8,7}, temp{900,600,800}, rho{1,1000,1000};
  unsigned calls = 0;
  auto integrate = [&](std::size_t slot, const State::Reactor&, const JlRates& rates,
                       State::Moles& y, double dt) {
    ++calls;
    JlVode::Work work{};
    return solver.advance(rates,y,dt,work) && work.steps==1 &&
           work.evaluations==1 && slot!=2;
  };
  auto advance = [&] {
    return reactor.advance<2>(SolverMode::coast,aux,fields,temp,rho,heat,
                              1024.f,true,integrate,source);
  };
  // Failure in field two must also discard the successful first trial.
  if (advance() || calls!=2 || fields!=State::Ensemble{initial,initial} ||
      aux!=initial || heat!=std::array<float,3>{9,8,7} || source!=std::array<double,8>{})
    return false;
  temp[2] = 500;
  calls = 0;
  // Only field one reacts. The auxiliary mean precedes nitrogen closure.
  return advance() && calls==1 && fields[1]==initial &&
         fields[0]==State::Scalar{.21875f,0,0,.03125f,.21875f,.09375f,.4375f,-32.f} &&
         source==std::array<double,8>{-.03125,0,0,.03125,-.03125,.09375,0,0} &&
         aux==State::Scalar{.234375f,0,0,.015625f,.234375f,.046875f,.5f,-32.f} &&
         heat==std::array<float,3>{9,float(500.+16000.*0x1p-28),0};
}

int main() {
  if (!pdf_group_test()) return 43;
  if (!jl_reactor_test()) return 38;
  if (!momentum_scalar_test()) return 39;
  if (!pressure_projection_test()) return 40;
  if (!predictor_test()) return 41;
  if (!sweep_test()) return 42;
  if (!pdf_state_test()) return 36;
  if (!pdf_transport_test()) return 35;
  if (!pdf_inputs() || !pdf_linear_test()) return 34;
  if (!registered_iem()) return 33;
  // Molecular diffusion drives noise with zero SGS viscosity. The limiting
  // species scales the complete Y/Y/h tuple by one common factor.
  std::array<double,3> noise_values{.2,.8,100},noise_lower{0,0,0},noise_upper{1,1,200};
  std::array<double,9> noise_gradient{2,0,0,-2,0,0,10,0,0};
  std::array<double,3> noise_output{99,99,99};
  esf::detail::StochasticSourceRequest noise_request{
      1.,.35,0.,.7,.5,1.,{1,0,0},noise_values.data(),noise_gradient.data(),
      noise_lower.data(),noise_upper.data(),3};
  auto noise_report=esf::detail::stochastic_source(noise_request,noise_output.data());
  if(noise_report.status!=portable::Status::success || !near(noise_report.attenuation,.4) ||
      !near(noise_output[0],.8) || !near(noise_output[1],-.8) ||
      !near(noise_output[2],4) || !near(noise_output[0]+noise_output[1],0)) return 24;
  const auto noise_saved=noise_output;
  noise_gradient[8]=NAN;
  if(esf::detail::stochastic_source(noise_request,noise_output.data()).status!=portable::Status::invalid_input ||
      noise_output!=noise_saved) return 25;
  noise_gradient[8]=0;
  if(esf::detail::stochastic_source(noise_request,noise_values.data()).status!=portable::Status::invalid_input ||
      noise_values[0]!=.2) return 26;
  noise_values[0]=0;noise_request.wiener[0]=-1;
  noise_report=esf::detail::stochastic_source(noise_request,noise_output.data());
  if(noise_report.status!=portable::Status::success || noise_report.attenuation!=0 ||
      noise_output!=std::array<double,3>{0,0,0}) return 27;
  esf::detail::IemSource source;
  if (esf::detail::iem_source(1e-9,1.8e-5,1e-4,2,8,.25,source)!=portable::Status::success ||
      !near(source.implicit_sink_density,236) || !near(source.explicit_source_density,59))
    return 20;
  const auto sentinel=source;
  const double largest=std::numeric_limits<double>::max();
  for (const auto& invalid:std::array<std::array<double,6>,8>{{
      {{0,1.8e-5,1e-4,2,8,.25}}, {{1e-9,-1,1e-4,2,8,.25}},
      {{1e-9,1.8e-5,-1,2,8,.25}}, {{1e-9,1.8e-5,1e-4,-2,8,.25}},
      {{1e-9,1.8e-5,1e-4,2,-8,.25}}, {{1e-9,1.8e-5,1e-4,2,8,NAN}},
      {{1e-9,largest,largest,2,8,.25}}, {{1e-9,1.8e-5,1e-4,2,8,largest}}}}) {
    if (esf::detail::iem_source(invalid[0],invalid[1],invalid[2],invalid[3],
          invalid[4],invalid[5],source)!=portable::Status::invalid_input ||
        source.explicit_source_density!=sentinel.explicit_source_density ||
        source.implicit_sink_density!=sentinel.implicit_sink_density) return 21;
  }
  if (esf::detail::iem_source(1e-9,1.8e-5,1e-4,2,8,-1e6,source)!=portable::Status::success ||
      !near(source.explicit_source_density,-236e6)) return 22;
  if (esf::detail::iem_source(1e-9,1.8e-5,1e-4,0,8,.25,source)!=portable::Status::success ||
      source.explicit_source_density!=0 || source.implicit_sink_density!=0) return 23;
  // Random123 Philox4x32-10 published all-zero known-answer vector.
  auto w = esf::detail::philox_words({0, 0, 0, 0}, {0, 0});
  if (w != std::array<std::uint32_t, 4>{0x6627e8d5, 0xe169c58d, 0xbc57ac4c,
                                        0x9b00dbd8})
    return 1;
  double f{};
  if (esf::detail::iem_factor(2, 1, 1, f) != portable::Status::success ||
      !near(f, 0.36787944117144233, 1e-15, 1e-14))
    return 2;
  combustion::ChemistryIdentity id{1, {{1, {1}, 0}, {1, {1}, 0}}, 42};
  double values[]{0.2, 0.8, 100, 0.8, 0.2, 300};
  esf::detail::Request q;
  q.accepted = {{0, 7, 1}, 42, 2, 2, values};
  q.expected_revision = q.accepted.revision;
  q.identity = &id;
  q.dt_s = 2;
  q.mixing_time_s = 1;
  esf::detail::Workspace work(2);
  double shifted[]{0,1,100,.4,.6,200,0,1,100,.4,.6,200},target[]{.1,.9,180};
  auto centered=work.recenter({{0,7,1},42,2,2,shifted},target);
  if(centered.status!=portable::Status::success ||
      !near(centered.relaxation_factor,.5) ||
      !near(centered.candidate.values[0],0) ||
      !near(centered.candidate.values[3],.2) ||
      !near(centered.means[0],.1) || !near(centered.means[2],180) ||
      !near(centered.candidate.values[2],155) || !near(centered.candidate.values[5],205)) return 28;
  // An interior target preserves the complete fluctuation amplitude.
  target[0]=.3;target[1]=.7;
  centered=work.recenter({{0,7,1},42,2,2,shifted},target);
  if(centered.status!=portable::Status::success || centered.relaxation_factor!=1 ||
      !near(centered.candidate.values[0],.1) || !near(centered.candidate.values[3],.5)) return 29;
  target[0]=0;target[1]=1;
  centered=work.recenter({{0,7,1},42,2,2,shifted},target);
  if(centered.status!=portable::Status::success || centered.relaxation_factor!=0 ||
      centered.candidate.values[0]!=0 || centered.candidate.values[3]!=0 ||
      centered.variances[0]!=0 || centered.means[2]!=180) return 30;
  target[0]=.1;target[1]=.9;
  centered=work.recenter({{0,7,1},42,4,2,shifted},target);
  if(centered.status!=portable::Status::success || !near(centered.relaxation_factor,.5) ||
      !near(centered.variances[0],.01)) return 31;
  // Borrowing both state and mean from the same workspace remains valid.
  centered=work.recenter(centered.candidate,centered.means);
  if(centered.status!=portable::Status::success || centered.relaxation_factor!=1 ||
      !near(centered.variances[0],.01) || !near(centered.means[0],.1)) return 32;
  const auto centered_view=centered.candidate;
  target[0]=-1;
  centered=work.recenter({{0,7,1},42,4,2,shifted},target);
  if(centered.status!=portable::Status::invalid_input || centered.candidate.values ||
      work.valid(centered_view) || shifted[0]!=0) return 33;
  auto r = work.advance(q);
  if (r.status != portable::Status::success ||
      !near(r.candidate.values[0], 0.3896361676485673) ||
      !near(r.variances[0], 0.01218017549129514) || r.means[2] != 200)
    return 3;
  auto old = r.candidate;
  q.accepted.revision.input_revision = 8;
  auto bad = work.advance(q);
  if (bad.status != portable::Status::stale_revision || bad.candidate.values ||
      work.valid(old))
    return 4;
  q.accepted.revision = q.expected_revision;
  for (std::size_t n : {2U, 4U, 6U, 8U, 16U}) {
    std::vector<std::array<double,3>> noise(n), retry(n);
    auto a = esf::detail::balanced_wiener(n, 0.25, {71,0,2,0,0,1},noise.data(),n);
    auto b = esf::detail::balanced_wiener(n, 0.25, {71,0,2,0,0,1},retry.data(),n);
    if (a != portable::Status::success || b != a || noise != retry)
      return 5;
    for (std::size_t p = 0; p < n / 2; ++p)
      for (unsigned d = 0; d < 3; ++d)
        if (noise[2 * p][d] + noise[2 * p + 1][d] != 0 ||
            std::abs(noise[2 * p][d]) != 0.5)
          return 6;
  }
  std::array<std::array<double,3>,16> buffer{};
  for (auto& row : buffer) row.fill(71);
  const auto original=buffer;
  for (std::size_t n : {0U,1U,3U,65U}) {
    if (esf::detail::balanced_wiener(n,.25,{},buffer.data(),buffer.size())!=
          portable::Status::invalid_input || buffer!=original) return 28;
  }
  if (esf::detail::balanced_wiener(16,.25,{},buffer.data(),8)!=
        portable::Status::capacity_exceeded || buffer!=original) return 29;
  if (esf::detail::balanced_wiener(16,NAN,{},buffer.data(),16)!=
        portable::Status::invalid_input || buffer!=original) return 30;
  double raw[]{2, -1}, y[]{0.25, 0.75}, corrected[]{99, 99};
  if (esf::detail::correct_species_flux(y, raw, 2, corrected) !=
          portable::Status::success ||
      corrected[0] != 1.75 || corrected[1] != -1.75)
    return 7;
  raw[1] = NAN;
  if (esf::detail::correct_species_flux(y, raw, 2, corrected) !=
          portable::Status::invalid_input ||
      corrected[0] != 1.75)
    return 8;
  // Zero turbulent diffusivity exactly ignores stochastic gradients;
  // deterministic molecular/source rate remains. No hidden clipping or
  // normalization.
  double rates[]{0.05, -0.05, 10, -0.05, 0.05, -10}, gradients[18];
  for (auto &x : gradients)
    x = NAN;
  q.dt_s = 1;
  q.tcr_control = 0;
  q.deterministic_rates = rates;
  q.gradients = gradients;
  r = work.advance(q);
  if (r.status != portable::Status::success || r.candidate.values[0] != 0.25 ||
      r.candidate.values[2] != 110 || r.candidate.values[5] != 290)
    return 9;
  q.turbulent_diffusivity_m2_s = 0.01;
  if (work.advance(q).candidate.values)
    return 10;
  q.turbulent_diffusivity_m2_s = 0;
  q.dt_s = 100;
  if (work.advance(q).status != portable::Status::conservation_failure ||
      values[0] != 0.2)
    return 11;
  // Four fields, same mean, independently tabulated exp(-2) variance ratio.
  double four[]{0.2, 0.8, 100, 0.8, 0.2, 300, 0.2, 0.8, 100, 0.8, 0.2, 300};
  q.accepted.values = four;
  q.accepted.fields = 4;
  q.dt_s = 2;
  q.tcr_control = 1;
  q.deterministic_rates = nullptr;
  q.gradients = nullptr;
  r = work.advance(q);
  if (r.status != portable::Status::success ||
      !near(r.variances[0], 0.01218017549129514) ||
      r.max_element_residual > 1e-14)
    return 12;
  esf::detail::Workspace small(1);
  if (small.advance(q).status != portable::Status::capacity_exceeded)
    return 13;
  // Uniform initial fields with complementary species gradients. Balanced
  // Wiener gives +/-0.05 exactly in each pair, hence variance 0.0025.
  double uniform[12]{.5, .5, 100, .5, .5, 100, .5, .5, 100, .5, .5, 100};
  double stochastic_gradient[36]{};
  for (std::size_t field = 0; field < 4; ++field) {
    stochastic_gradient[field * 9] = .1;
    stochastic_gradient[field * 9 + 3] = -.1;
  }
  q.accepted.values = uniform;
  q.gradients = stochastic_gradient;
  q.dt_s = 1;
  q.tcr_control = 0;
  q.turbulent_diffusivity_m2_s = .125;
  r = work.advance(q);
  if (r.status != portable::Status::success || !near(r.means[0], .5) ||
      !near(r.variances[0], .0025))
    return 14;
  std::cout << "ESF focused PASS\n";
}
