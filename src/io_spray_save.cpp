// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_coast_spray_detail.hpp"
#include "pdf_kerosene_detail.hpp"
#include <cstdio>

namespace hundun::detail {

bool SprayRun::finish(CoastBlock& a) {
  // Keep the imbalance of the actual projected equation separate from
  // the independent double-precision inventory and auxiliary EOS rate.
  const auto* flag=a.i("imbflag");
  const auto *rate=a.f("drhodt"),*rho=a.f("rho"),*old=a.f("rhold"),*vol=a.f("ajc");
  const auto *u=a.f("gi"),*v=a.f("gj"),*w=a.f("gk");
  const PdfLayout box{a.nx,a.ny,a.nz};
  double ledger[9]{};
  box.each(0,[&](const int*,int p,int q) {
    if (!flag[p]) return;
    const double storage=double(rate[p])*vol[p];
    const double projected=double((rho[p]-old[p])/a.dt)*vol[p];
    const double change=(double(rho[p])-old[p])*vol[p]/a.dt;
    const double net=(double(u[p+1])-u[p])+(double(v[p+a.sy])-v[p])+(double(w[p+a.sz])-w[p]);
    const double source=-state.mass_kg_s[q];
    ledger[0]+=storage;
    ledger[1]+=change;
    ledger[2]+=net;
    ledger[3]+=source;
    ledger[4]+=projected+net-source;
    ledger[5]+=std::abs(projected+net-source);
    ledger[7]+=std::abs(change+net-source);
    ledger[8]+=projected;
    ledger[6]+=std::abs(projected)+std::abs(net)+std::abs(source);
  });
  MPI_Allreduce(MPI_IN_PLACE,ledger,9,MPI_DOUBLE,MPI_SUM,a.comm);
  for (double term:ledger) if (!std::isfinite(term)) return false;
  if (!a.rank) std::printf("CONTINUITY kg_s storage_aux=%.12g storage_carrier=%.12g net=%.12g source=%.12g "
      "residual=%.12g L1=%.12g magnitude=%.12g projected=%.12g carrier_residual=%.12g carrier_L1=%.12g aux_residual=%.12g\n",
      ledger[0],ledger[1],ledger[2],
      ledger[3],ledger[4],ledger[5],ledger[6],ledger[8],ledger[1]+ledger[2]-ledger[3],ledger[7],
      ledger[0]+ledger[2]-ledger[3]);
  if (!update_kerosene_mixing(a,*gas)) return false;
  // Finish the gas boundary pass before particles sample the two-layer
  // velocity storage. Do not clear the exchanged mechanical pressure.
  float* velocity=a.f("f");
  for (int p=0;p<a.n;++p)
    if (!flag[p]) velocity[p]=velocity[p+a.n]=velocity[p+2*a.n]=0.f;
  CoastSprayReport r;
  if (!advance_spray(a,grid,layout,injection,state,*gas,pressure,r)) return false;
  if (!a.rank) {
    std::printf("FRAGMENTS policy=%s restored=%d deferred=%d parked=%d deferred_kg=%.12g\n",
                injection.prefix ? "prefix" : "all",r.restored,r.deferred,r.parked,r.deferred_kg);
    std::printf("SPRAY step=%d liquid_step=%d added=%d crossed=%d reflected=%d escaped=%d "
                "breakups=%d generated=%d depleted=%d daughters=%d active=%d evaporated=%d residual_kg=%.12g\n",
                state.history.step,state.history.spray_step,r.injected,r.crossed,r.reflected,
                r.escaped,r.breakups,2*r.breakups,r.depleted_daughters,r.daughters,r.active,r.evaporated,r.liquid_residual_kg);
    std::printf("LIQUID initial_kg=%.12g injected_kg=%.12g escaped_kg=%.12g final_kg=%.12g\n",
                r.initial_kg,r.injected_kg,r.escaped_kg,r.final_kg);
    std::printf("EXCHANGE raw_kg_s=%.12g target_kg_s=%.12g applied_kg_s=%.12g scale=%.12g alpha=%.12g\n",
                r.raw_kg_s,r.target_kg_s,r.applied_kg_s,r.scale,r.alpha);
    const double combined=(ledger[1]+ledger[2])*a.dt+r.final_kg+r.escaped_kg-r.injected_kg-r.initial_kg;
    std::printf("COUPLING combined_kg=%.12g lag_kg=%.12g relaxation_kg=%.12g normalization_kg=%.12g\n",
                combined,(ledger[3]-r.applied_kg_s)*a.dt,(r.applied_kg_s-r.target_kg_s)*a.dt,
                (r.target_kg_s-r.raw_kg_s)*a.dt);
    std::printf("SOURCE raw_W=%.12g applied_W=%.12g raw_N=%.10g,%.10g,%.10g "
                "applied_N=%.10g,%.10g,%.10g raw_dfdv=%.10g applied_dfdv=%.10g\n",
                r.raw_heat_w,r.applied_heat_w,r.raw_force_n[0],r.raw_force_n[1],r.raw_force_n[2],
                r.applied_force_n[0],r.applied_force_n[1],r.applied_force_n[2],
                r.raw_dfdv_kg_s,r.applied_dfdv_kg_s);
  }
  return a.minimum(state.history.step==*a.i("istep")+1 ? 1.f : 0.f)>0;
}

void SprayRun::inventory(CoastBlock& a,int step) const {
  const auto* fluid=a.i("imbflag");
  const auto *v=a.f("ajc"),*rho=a.f("rho"),*t=a.f("temp"),*heat=a.f("heat_fg");
  const auto* y=a.f("fsc");
  const int fuel=gas->vapor();
  double local[9]{},sum[9]{};
  float low=std::numeric_limits<float>::max(),high=0;
  const PdfLayout box{a.nx,a.ny,a.nz};
  box.each(0,[&](const int*,int p,int q) {
    if (!fluid[p]) return;
    const double volume=std::abs(v[p]);
    low=std::min(low,t[p]); high=std::max(high,t[p]);
    ++local[0]; local[1]+=volume;
    local[2]+=volume*rho[p];
    local[3]+=volume*t[p];
    local[4]+=volume*y[p*a.pdf.components+fuel]*gas->weight()[fuel];
    local[5]+=volume*heat[p];
    local[6]-=state.mass_kg_s[q];
  });
  const auto bc=predictor_boundary(a);
  const float* flux[]={a.f("gi"),a.f("gj"),a.f("gk")};
  bc.faces([&](int face,int,int p,int ghost,int mark) {
    if (!fluid[p] || (mark!=-1 && mark!=-2)) return;
    const float m=flux[face/2][face%2 ? ghost : p];
    local[mark==-1 ? 7 : 8]+=(face%2 ? -m : m)*(mark==-1 ? 1 : -1);
  });
  MPI_Reduce(local,sum,9,MPI_DOUBLE,MPI_SUM,0,a.comm);
  low=a.minimum(low); high=a.maximum(high);
  if (!a.rank) std::printf("INVENTORY step=%d fluid=%.0f volume=%.16g mass_kg=%.16g "
        "integral_T=%.16g integral_Yfuel=%.16g heat_W=%.12g T_min=%.9g T_max=%.9g "
        "source_kg_s=%.12g inlet_kg_s=%.12g outlet_kg_s=%.12g\n",
        step,sum[0],sum[1],sum[2],sum[3],sum[4],sum[5],low,high,sum[6],sum[7],sum[8]);
}

bool SprayRun::publish(CoastBlock& a,const CoastRestartLayout& restart,const CaseConfig& c,
                       const std::filesystem::path& output) const {
  const auto staging=output/"Restart.pending";
  bool ok=true;
  if (!a.rank) {
    std::error_code ec;
    ok=std::filesystem::create_directory(staging,ec);
  }
  if (!a.minimum(ok ? 1.f : 0.f)) return false;
  try {
    const CoastRestartClock clock{c.step,c.time,a.dt};
    write_coast_restart(coast_restart_files(staging,a.rank),restart,clock,a.f("f"),
                        a.n*a.pdf.state_width(),a.f("p"),a.n,{true,true});
    write_coast_spray(staging,a.rank,restart,clock,state);
  } catch (const std::exception& e) {
    std::fprintf(stderr,"COAST rank=%d spray output=%s\n",a.rank,e.what());
    ok=false;
  }
  if (!a.minimum(ok ? 1.f : 0.f)) return false;
  if (!a.rank) {
    std::error_code ec;
    std::filesystem::rename(staging,output/"Restart",ec);
    ok=!ec;
  }
  return a.minimum(ok ? 1.f : 0.f)>0;
}

}  // namespace hundun::detail
#endif
