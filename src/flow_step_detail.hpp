// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "io_coast_screen_detail.hpp"
#include "device_run_detail.hpp"

#include "bc_coast_detail.hpp"
#include "flow_grid_detail.hpp"
#include "flow_projection_detail.hpp"
#include "flow_velocity_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "flow_storage_detail.hpp"
#include "flow_impedance_detail.hpp"
#include "linsys_ij_detail.hpp"
#include "turb_vreman_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace hundun::detail {

// Accumulate the actual changes as they are written. Cell statistics are
// volume weighted. Face statistics use only within-block fluid pairs, so
// a duplicated partition face is never counted toward the interior RMS.
struct FlowBudget {
  enum Index { volume, predictor, correction, increment, pressure, faces,
               incoming, change, delivered, inlet, outlet, interface_net, count };
  std::array<double,count> sum{};

  void cell(double vol,double dp,int p,const CorrectionGrid::Views& past,
            const CorrectionGrid::Views& trial,const CorrectionGrid::Vector& next) {
    sum[volume]+=vol;
    sum[pressure]+=vol*dp;
    for (int d=0;d<3;++d) {
      const double u=past[d][p],v=trial[d][p],w=next[d];
      sum[predictor]+=vol*(v-u)*(v-u);
      sum[correction]+=vol*(w-v)*(w-v);
      sum[increment]+=vol*(w-u)*(w-u);
    }
  }

  void face(double before,double after,int mark,bool low,bool edge) {
    if (!edge) {
      ++sum[faces];
      sum[incoming]+=before*before;
      sum[change]+=(after-before)*(after-before);
      sum[delivered]+=after*after;
    } else {
      const double out=low ? -after : after;
      if (mark==-1) sum[inlet]-=out;
      else if (mark==-2) sum[outlet]+=out;
      else if (mark==-100) sum[interface_net]+=out;
    }
  }
};

struct FlowSweep {
  // U, V, W, mixture fraction and pressure increment, in execution order.
  std::array<PdfResult,5> equation{};
  float peak_mach{};
  bool velocity_tvd{};
  FlowBudget budget;
};

// Compact rows and trial vectors share one halo. The transported fields
// retain two layers for the face limiter and the pressure gradient.
struct FlowWork {
  RadiationBoundary radiation;
  DeviceRun* accelerator{};
  PdfLayout box;
  std::vector<PdfRow> rows;
  std::vector<float> x, volume;
  std::vector<int> fluid;
  std::vector<PressureFaces> conductance;
  std::vector<float> remainder, incoming, material, kinetic;
  std::vector<double> stress, mixture, response, enthalpy_shift;
  // End mass [kg], kinetic and stress increment per volume [Pa], and
  // the separate step-start inlet velocity correction [J/kg].
  struct GasWork { double mass, motion, inlet; };
  std::vector<GasWork> gas_work;
  bool total_energy{};
  bool topology_checked{};
  // Per-face end-velocity correction, valid only inside this outer loop.
  struct OutletShift { int ghost; CorrectionGrid::Vector velocity; };
  std::vector<OutletShift> outlet;
  std::vector<unsigned char> inlet, regular;

  template<class View>
  explicit FlowWork(View& a)
      : box{a.nx,a.ny,a.nz}, rows(box.compact()), x(rows.size()),
        volume(rows.size()), fluid(rows.size()), inlet(a.n), regular(a.n) {
    if constexpr(std::is_same_v<View,CoastBlock>)accelerator=a.device;
    if (a.use_ij) {
      conductance.resize(rows.size());
      remainder.resize(rows.size());
    }
    const auto* vol = a.f("ajc");
    const auto* flag = a.i("imbflag");
    std::copy_n(a.i("inlet"),a.n,inlet.data());
    box.each(1,[&](const int*,int p,int q) {
      volume[q] = vol[p];
      fluid[q] = flag[p];
    });
    auto g = flow_grid(a);
    if (*a.f("alpha")!=0.f)
      for (int p=0; p<a.n; ++p) regular[p] = g.regular(p);
  }

  int compact(int p) const {
    const int sx = box.nx+4, sz = sx*(box.ny+4);
    return p%sx-1+(box.nx+2)*(p%sz/sx-1+(box.ny+2)*(p/sz-1));
  }

  template<class View>
  PdfResult solve(View& a, int c, [[maybe_unused]] IjHierarchy* hierarchy=nullptr,
                  [[maybe_unused]] int correction=0) {
    const bool pressure = c==3;
    auto* trial = a.f("f")+c*a.n;
    box.each(1,[&](const int*,int p,int q) { x[q] = pressure ? 0.f : trial[p]; });
    const float scale = a.f("rnorm")[c], tol = a.f("tol")[c];
    const unsigned cap = a.i("icycl")[c];
    auto& comm = a.linear();
    PdfResult result{};
    if (!pressure && accelerator) {
      device::Batch batch{};
      batch.count=1;
      batch.small=a.small;
      batch.control[0]={scale,tol,cap};
      if(!accelerator->transport(batch,rows.data(),nullptr,x.data(),&result))
        return {0,0.f,std::numeric_limits<float>::infinity(),false};
    } else if (!pressure) {
      result = kBicgstab.solve(rows.data(),x.data(),box.nx,box.ny,box.nz,scale,tol,cap,a.small,comm);
    } else if (a.use_ij) {
#ifdef HUNDUN_COAST_IJ
      result = solve_ij(a,rows.data(),x.data(),volume.data(),fluid.data(),tol,int(cap),
                        conductance.empty() ? nullptr : conductance.data(),
                        remainder.empty() ? nullptr : remainder.data(),hierarchy,correction);
#else
      return {0,0.f,std::numeric_limits<float>::infinity(),false};
#endif
    } else {
      result = solve_projection(SolverMode::coast,rows.data(),x.data(),volume.data(),fluid.data(),
                                box.nx,box.ny,box.nz,scale,tol,cap,a.small,comm);
    }
    if (result.valid && !pressure)
      box.each(0,[&](const int*,int p,int q) { trial[p] = x[q]; });
    return result;
  }

  template<class View>
  void pressure_field(View& a,const PredictorBoundary& bc,const CorrectionGrid& g,float* dp, const float* extra=nullptr) const {
    // The IJ residual exchange has already filled one compact layer.
    // A corner can read an edge on a second rank during the full exchange.
    std::fill_n(dp,a.n,0.f);
    box.each(a.liquid && a.use_ij ? 1 : 0,[&](const int*,int p,int q) { dp[p]=extra ? extra[q] : x[q]; });
    a.exchange(dp,2,a.liquid!=nullptr);
    if (a.liquid)
      for (int p=0;p<a.n;++p) if (!g.flag[p]) dp[p]=0.f;
    // Physical Neumann patches are filled after the immersed mask, even
    // where the exterior cell is solid. The gradient keeps its own mask.
    bc.faces([&](int,int,int p,int q,int mark) {
      if (a.fixed_pressure() && !a.liquid && mark==-2) {
        dp[q]=0.f;
        a.f("p")[q]=0.f;
      }
      else correction_patch(dp,p,q-p,mark);
    });
  }
};

template<class View>
bool flow_transport(View& a, FlowWork& work, const PredictorBoundary& bc, FlowSweep& sweep) {
  using Field = MomentumState::Field;
  const auto vector = [&](const float* u) -> Field { return {u,u+a.n,u+2*a.n}; };
  auto* f = a.f("f");
  const auto* previous_field = a.f("fold");
  PdfGrid grid{{a.nx,a.ny,a.nz},{{
      {a.f("w1"),a.f("gi"),a.f("x"),{a.f("b11"),a.f("b12"),a.f("b13")}},
      {a.f("w2"),a.f("gj"),a.f("y"),{a.f("b21"),a.f("b22"),a.f("b23")}},
      {a.f("w3"),a.f("gk"),a.f("z"),{a.f("b31"),a.f("b32"),a.f("b33")}}
    }},a.f("ajc"),a.f("rho"),a.f("visc"),a.f("gam_sgs"),
    a.f("imbflag_real"),a.i("imbmark"),work.inlet.data(),nullptr,
    vector(f),{a.f("dpdx"),a.f("dpdy"),a.f("dpdz")}};
  const float eps = *a.f("uround");
  const int widths[] = {a.ny+4,a.nz+4,a.nx+4};
  const auto exchange = [&](float* values) { exchange_inner(a,values); };
  for (int j=0; j<4; ++j) {
    const int c = j==3 ? 4 : j;
    if (c==4 && a.i("icycl")[c]==0) continue;
    const bool limited = kTvd.selected(a.i("tvd")[c]);
    auto patch = [&](int side,int u,int v,int slot) {
      const int p = u+1+(v+1)*widths[side/2];
      const int mark = bc.marker[side][p];
      const bool imposed = mark==-1 || (c<3 && (mark==-5 || mark==-50));
      const int index = p*bc.fields+(c<3 ? slot : c);
      return PdfBoundary{mark,imposed ? bc.data[side][index] : 0.f,true};
    };
    if (c<3) {
      const MomentumState state{
        grid,{a.f("xv"),a.f("yv"),a.f("zv")},vector(a.f("fbar")),vector(previous_field),
        vector(a.f("fstat")),{a.f("imbnormx"),a.f("imbnormy"),a.f("imbnormz")},
        a.f("imb_wall_dist"),a.f("rhobar"),a.dt,a.small,eps,limited,
        *a.i("ibm_wall_function_enabled")!=0,
        *a.i("ibm_wall_damping_enabled") ? *a.f("ibm_wall_damping_target_cfl") : 0.f,
        *a.f("ibm_wall_damping_max_multiplier"),a.liquid};
      const auto emit = [&](int p,const PdfRow&,const PdfRow&,const PdfRow&,
                            const PdfRow& row,float,MomentumState::Vector) {
        work.rows[work.compact(p)] = row;
      };
      if (!state.assemble(SolverMode::coast,c,patch,exchange,emit)) return false;
    } else {
      grid.density = a.f("rhobar");
      if (!a.fuel_patch.empty()) {
        grid.feed=a.fuel_patch.data()+a.pdf.flow;
        grid.supply=a.f("start_gj");
      }
      const auto emit = [&](int,int q,const PdfRow&,const PdfRow&,const PdfRow& row) {
        work.rows[q] = row;
      };
      if (!assemble_scalar(SolverMode::coast,grid,a.dt,a.f("gam"),f+c*a.n,previous_field+c*a.n,
                           limited,a.small,eps,patch,exchange,emit)) return false;
    }
    auto& result = sweep.equation[j];
    result = work.solve(a,c);
    if (!result.valid || !bc.apply(c,f+c*a.n,{f,f+a.n,f+2*a.n},[&](float* x) { a.exchange(x,2,a.liquid!=nullptr); }))
      return false;
  }
  return true;
}

// A pure Neumann spray projection balances its source and outlet
// before the pressure solve. Reuse the same inventory on all sweeps.
bool balance_outlet(CoastBlock& a,FlowWork& work,const PredictorBoundary& bc,
                    const CorrectionGrid& g,float* const* flux);
bool commit_outlet(CoastBlock& a,FlowWork& work,const PredictorBoundary& bc,
                   const CorrectionGrid& g,float* const* flux,bool trace);

// Each face is visited once in this partition, including the two sides of
// an MPI interface. A prescribed immersed inlet supplies its own mass flux.
template<class View>
bool flow_project(View& a, FlowWork& work, const PredictorBoundary& bc, FlowSweep& sweep,
                  CoastCpu* cpu=nullptr, bool trace=false) {
  using Grid = CorrectionGrid;
  const auto g = flow_grid(a);
  auto* f = a.f("f");
  // The spray carrier is the harmonic density at both time levels.
  // Its auxiliary EOS rate remains available for the independent audit.
  const auto* old_carrier=a.liquid ? a.f("rhold") : nullptr;
  auto* dp = f+3*a.n;
  auto* previous_field = a.f("fold");
  auto* centered = a.f("rhobar");
  auto* gamma = a.f("gam");
  // After centering, reinstate the external inlet density before
  // applying the pressure increment to this layer. The face prediction
  // still uses the midpoint density computed at sweep entry.
  bc.faces([&](int face,int i,int,int q,int mark) {
    if (mark==-1) {
      const float value=bc.data[face][bc.fields*i+bc.fields-1];
      a.f("rho")[q]=value;
      if (a.liquid) centered[q]=value;
    }
  });
  std::fill_n(gamma,a.n,a.dt);
  const Grid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  const Grid::Views current{f,f+a.n,f+2*a.n}, past{previous_field,previous_field+a.n,previous_field+2*a.n};
  const float alpha = *a.f("alpha");
  float* flux[] = {a.f("gi"),a.f("gj"),a.f("gk")};
  float* sensitivity[] = {a.f("fi"),a.f("fj"),a.f("fk")};
  const Grid::Views gradient{a.f("dpdx"),a.f("dpdy"),a.f("dpdz")};
  const Grid::Views mass{flux[0],flux[1],flux[2]};
  const Grid::Views derivative{sensitivity[0],sensitivity[1],sensitivity[2]};
  const auto* inlet = a.f("start_gj");
  auto faces = [&](int p,const Grid::Marks& marks,const auto& pos,auto apply) {
    for (int d=0; d<3; ++d) {
      const int s = g.stride[d];
      auto face = [&](int b,int mark,bool low) {
        const float supply = d==1 && work.inlet[b] && !g.flag[b-s] ? inlet[b] : 0.f;
        apply(d,b,mark,low,supply);
      };
      if (pos[d]==0) face(p,marks[2*d],true);
      face(p+s,marks[2*d+1],false);
    }
  };
  flow_each(a,[&](int p,const Grid::Marks& marks,const auto& pos) {
    faces(p,marks,pos,[&](int d,int b,int mark,bool low,float supply) {
      const int left = b-g.stride[d];
      if (mark!=-100 && !Grid::outlet(mark) && (a.compress_row() || a.liquid || mark!=-2))
        gamma[low ? left : b] = 0.f;
      // In the spray projection the face pressure correction uses the
      // full dt. Average density as in momentum, but use the new normal
      // velocity so its correction has the same weight. Keep fixed inlets.
      const auto& start = (a.liquid || a.acoustic) && mark!=-1 ? current : past;
      auto q = g.predict(d,left,vertex,start,current,centered);
      q = g.boundary(q,d,left,mark,supply);
      q.mass = a.smooth_flux() ? g.smooth(d,left,mark,low,q.mass,work.regular.data(),alpha)
                              : g.cartesian(d,left,mark,low,q.mass,gradient);
      flux[d][b] = (a.shared && (mark==-3 || mark==-5)) ? 0.f : g.boundary(q,d,left,mark,supply).mass;
      sensitivity[d][b] = q.sensitivity;
    });
  });
  if (a.prescribe_air()) apply_coast_air_flux(a);

  flow_each(a,[&](int p,const Grid::Marks& marks,const auto&) {
    auto row = g.project(p,mass);
    if (a.compress_row()) g.compress(row,p,marks,derivative);
    if (a.liquid && g.flag[p])
      row.rhs-=a.liquid->mass_kg_s[work.compact(p)]/std::abs(g.volume[p]);
    row.rhs -= old_carrier ? (g.density[p]-old_carrier[p])/g.dt : g.rate[p];
    g.external(row,p,marks,mass,!a.fixed_pressure() || a.liquid);
    const float diagonal=row.center;
    g.immersed(row,p,marks);
    if (!a.compress_row() && g.flag[p] && !row.xm && !row.xp && !row.ym &&
        !row.yp && !row.zm && !row.zp && !g.flag[p-1] && !g.flag[p+1] &&
        !g.flag[p-a.sy] && !g.flag[p+a.sy] && !g.flag[p-a.sz] && !g.flag[p+a.sz] &&
        std::abs(row.center)<=64.f*g.epsilon*std::abs(diagonal)) {
      // Six closed faces have no pressure DOF. Never absorb a source.
      row.center=row.rhs==0.f ? 1.f : 0.f;
    }
    const int q=work.compact(p);
    work.rows[q] = row;
    if (!work.conductance.empty() && g.flag[p]==1) {
      // Use the exact same oriented face mobility in the matrix and
      // flux correction. Summing large links before removing the solid
      // neighbors in float can leave a spurious pressure reference.
      auto& face=work.conductance[q];
      face={};
      for (int j=0;j<6;++j) {
        const int d=j/2, s=g.stride[d];
        const float k=g.mobility(d,j%2 ? p : p-s);
        if ((!a.acoustic && !a.liquid && marks[j]==-2) || Grid::outlet(marks[j])) face.fixed+=k;
        else if (marks[j]==-100 && g.flag[j%2 ? p+s : p-s]==1) face.link[j]=k;
      }
    }
  });
  if (a.acoustic) {
    return project_storage(a,work,bc,sweep,g,flux,trace,cpu);
  }
  if (a.liquid && !balance_outlet(a,work,bc,g,flux)) return false;
  auto& result = sweep.equation[4];
  const auto pressure_tick=cpu ? CoastCpu::now() : 0.;
  result = work.solve(a,3);
  if (cpu) cpu->pressure.record(pressure_tick);
  if (!result.valid) return false;
  work.pressure_field(a,bc,g,dp);
  std::vector<float> extra;
  if (!work.remainder.empty()) {
    extra.resize(a.n);
    work.pressure_field(a,bc,g,extra.data(),work.remainder.data());
  }
  const float* tail=extra.empty() ? nullptr : extra.data();

  auto* density = a.f("rho");
  auto* rate = a.f("drhodt");
  auto* pressure = a.f("p");
  const int extent[]={a.nx,a.ny,a.nz};
  flow_each(a,[&](int p,const Grid::Marks& marks,const auto& pos) {
    const auto update = g.correct(p,dp,marks,current,a.compress_row() ? 1.f : 0.f,tail,
                                  a.liquid ? centered : nullptr);
    if (trace && g.flag[p])
      sweep.budget.cell(std::abs(g.volume[p]),dp[p],p,past,current,update.velocity);
    for (int d=0; d<3; ++d) f[p+d*a.n] = update.velocity[d];
    density[p] = update.density;
    rate[p] = update.rate;
    faces(p,marks,pos,[&](int d,int b,int mark,bool low,float supply) {
      const float before=flux[d][b];
      float value = a.liquid && (mark==-2 || mark==-1) ? before : g.corrected_flux(d,b,mark,before,dp,tail);
      if (a.compress_row())
        value+=g.density_flux(d,b,mark,low,sensitivity[d][b],dp);
      const float after=g.boundary({value,0.f},d,b-g.stride[d],mark,supply).mass;
      flux[d][b]=after;
      if (trace && g.flag[p]) {
        const bool edge=low || pos[d]+1==extent[d];
        if (edge || g.flag[b]) sweep.budget.face(before,after,mark,low,edge);
      }
    });
  });
  if (a.prescribe_air()) apply_coast_air_flux(a);
  // The density update extends one layer beyond the velocity solve.
  // Use the local pressure increment, including physical patch values.
  if (a.compress_row()) work.box.each(1,[&](const int* pos,int p,int) {
    if (pos[0]>=0 && pos[0]<a.nx && pos[1]>=0 && pos[1]<a.ny &&
        pos[2]>=0 && pos[2]<a.nz) return;
    if (g.flag[p]!=1) return;
    const float change=g.derivative[p]*dp[p];
    density[p]+=change;
    rate[p]+=change/g.dt;
  });
  for (int p=0; p<a.n; ++p) pressure[p] += dp[p];
  for (int c=0; c<3; ++c) {
    if (!bc.apply(c,f+c*a.n,{f,f+a.n,f+2*a.n},[&](float* v) { a.exchange(v,2,a.liquid!=nullptr); },true))
      return false;
  }
  if (a.liquid && !commit_outlet(a,work,bc,g,flux,trace)) return false;
  bc.edges(density);
  a.exchange(pressure,2,a.liquid!=nullptr);
  return true;
}

// Advance the compressible PDF branch after chemistry. The caller owns
// step-start history, geometry, inlet forcing, viscosity and the initial
// pressure gradient. Use trial storage and discard it on failure. The
// pressure work rate is committed only after the final correction.
template<class View>
bool advance_flow(View& a, int itnum, std::vector<FlowSweep>& log,
                  CoastCpu* cpu=nullptr, float tvd_mach=.6f, bool trace=false) {
  log.clear();
  if (itnum<=0 || !(a.dt>0) ||
      *a.i("ibm_sharp_wall_gc2") || *a.i("ibm_sharp_wall_g1")) return false;
  const auto* cap = a.i("icycl");
  if (cap[5]!=0) return false;
  auto* tvd = a.i("tvd");
  if (!kTvd.supports(tvd[3]) || !kTvd.supports(tvd[4])) return false;
  for (int c=0; c<4; ++c) if (cap[c]<=0) return false;
  if (cap[4]<0 || (!cap[4] && !a.liquid && !a.shared)) return false;
  auto bc = predictor_boundary(a);
  if (a.liquid || a.shared) bc.vertex={a.f("xv"),a.f("yv"),a.f("zv")};
  if (a.shared) bc.reverse_flow=a.shared->reverse_flow;
  if (a.radiation_outlet) bc.signed_exit=true;
  if (bc.fields!=a.pdf.patch_width() || a.low("fsth")!=1 || a.n!=bc.box.cells()) return false;
  FlowWork work(a);
  auto* f = a.f("f");
  auto* bar = a.f("fbar");
  const auto* previous_field = a.f("fold");
  const auto* flag = a.i("imbflag");
  const auto* derivative = a.f("drhodp");
  const auto* density = a.f("rho");
  const auto* previous = a.f("rhold");
  auto* centered = a.f("rhobar");
  const auto midpoint = [&](int components) {
    for (int p=0; p<components*a.n; ++p) bar[p] = .5f*(previous_field[p]+f[p]);
  };
  const auto mask = [&] { mask_velocity(work.box,flag,f,f+a.n,f+2*a.n); };
  if (a.acoustic && !prepare_storage(a,work)) return false;
  if(a.acoustic && (a.liquid || a.conservative_pdf))work.incoming.resize(3*a.n);
  log.reserve(itnum);
  // The configured outer count is independent of the five inner stopping
  // tests. The second and subsequent sweeps use the corrected flow state.
  for (int iter=0; iter<itnum; ++iter) {
    for (int p=0; p<a.n; ++p) centered[p] = centered_density(density[p],previous[p]);
    midpoint(6);
    if (iter>0 && (!pressure_gradient(a) || !refresh_vreman(a))) return false;
    log.emplace_back();
    mask();
    float peak = 0.f;
    work.box.each(0,[&](const int*,int p,int) {
      if (!flag[p]) return;
      const float u=f[p], v=f[p+a.n], w=f[p+2*a.n];
      peak = std::max(peak,std::sqrt(u*u+v*v+w*w)*std::sqrt(derivative[p]));
    });
    // Preserve the gas-only fixed and acoustic TVD choice independently of EOS.
    tvd[0] = tvd[1] = tvd[2] = (a.force_tvd() || peak>tvd_mach) ? kTvd.flag : 0;
    log.back().peak_mach=peak;
    log.back().velocity_tvd=tvd[0]!=0;
    auto tick=cpu ? CoastCpu::now() : 0.;
    if (!flow_transport(a,work,bc,log.back())) return false;
    if (cpu) cpu->momentum.record(tick);
    mask();
    // The velocity predictor extrapolates the new owner to the ghost.
    // Keep the last projection's normal offset so the Neumann condition
    // acts on the change in velocity rather than erasing the face balance.
    if (a.liquid) for (const auto& shift:work.outlet)
      for (int d=0;d<3;++d) f[shift.ghost+d*a.n]+=shift.velocity[d];
    midpoint(3);
    if (cpu) tick=CoastCpu::now();
    work.total_energy=a.acoustic && !work.incoming.empty() && iter+1==itnum;
    auto& incoming=work.incoming;
    if(!incoming.empty()){
      std::copy_n(a.f("gi"),a.n,incoming.data());
      std::copy_n(a.f("gj"),a.n,incoming.data()+a.n);
      std::copy_n(a.f("gk"),a.n,incoming.data()+2*a.n);
    }
    if (!flow_project(a,work,bc,log.back(),cpu,trace)) return false;
    if(iter==0 && itnum>1 && !incoming.empty()){
      work.material.swap(incoming);
      incoming.resize(3*a.n);
    }
    if (cpu) cpu->continuity.record(tick);
  }

  if (a.acoustic && !refresh_storage(a,work,true)) return false;
  auto* rate = a.f("dpdt");
  const auto* pressure = a.f("p");
  const auto* previous_pressure = a.f("pold");
  const auto* sgs = a.f("gam_sgs");
  const auto* visc = a.f("visc");
  auto* gamma = a.f("gam");
  for (int p=0; p<a.n; ++p) {
    rate[p] = a.acoustic ? (pressure[p]-previous_pressure[p])/a.dt :
              a.compress_row() ? pressure_rate(rate[p],pressure[p],previous_pressure[p],a.dt,true) : 0.f;
    gamma[p] = sgs[p]+visc[p];
  }
  return !a.shared || shared_outlet(a);
}

}  // namespace hundun::detail
