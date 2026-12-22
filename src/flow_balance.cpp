// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_coast_spray_detail.hpp"
#include "flow_step_detail.hpp"
#include <cstdio>

namespace hundun::detail {
namespace {

// Select a reproducible datum without using the pressure from another run.
// The largest outlet cell minimizes sensitivity to roundoff in its redundant row.
bool connected(CoastBlock& a, FlowWork& w,const PredictorBoundary& bc,
               const CorrectionGrid& g,std::vector<float>& reached) {
  struct { float volume; int rank; } best{0.f,a.rank};
  int start=-1;
  bc.faces([&](int,int,int p,int,int mark) {
    if (mark==-2 && g.flag[p]==1 && g.volume[p]>best.volume) {
      best.volume=g.volume[p];
      start=w.compact(p);
    }
  });
  if (MPI_Allreduce(MPI_IN_PLACE,&best,1,MPI_FLOAT_INT,MPI_MAXLOC,a.comm)!=MPI_SUCCESS ||
      !(best.volume>0.f)) return false;
  if (best.rank==a.rank) {
    a.pressure_reference=start;
    reached[start]=1.f;
    std::printf("DATUM rank=%d cell=%d volume=%.12g outlet_increment_Pa=0\n",a.rank,start,best.volume);
  }
  const int sy=a.nx+2, sz=sy*(a.ny+2);
  const int offsets[]={-1,1,-sy,sy,-sz,sz};
  std::vector<int> frontier;
  // Visit local connected components by flood fill. Only new interface
  // seeds require another exchange. Never couple independent cavities.
  for (;;) {
    a.linear().exchange(reached.data());
    frontier.clear();
    w.box.each(0,[&](const int*,int,int q) {
      if (reached[q] || w.fluid[q]!=1) return;
      for (int j=0;j<6;++j)
        if (w.conductance[q].link[j]>0.f && reached[q+offsets[j]]) {
          reached[q]=1.f;
          frontier.push_back(q);
          break;
        }
    });
    if (a.maximum(frontier.empty() ? 0.f : 1.f)==0.f) break;
    // Halo entries must be set only by their owners.
    for (std::size_t i=0;i<frontier.size();++i) {
      const int q=frontier[i];
      for (int j=0;j<6;++j) {
        const int p=q+offsets[j];
        if (w.conductance[q].link[j]<=0.f || reached[p]) continue;
        if (w.conductance[p].link[j^1]<=0.f) continue;
        reached[p]=1.f;
        frontier.push_back(p);
      }
    }
  }
  return true;
}

bool constrain_storage(CoastBlock& a, FlowWork& w,const PredictorBoundary& bc,
                       const CorrectionGrid& g) {
  std::vector<float> open(w.rows.size());
  if (!connected(a,w,bc,g,open)) return false;
  double terms[7]{};
  const float* old=a.f("rhold");
  float* rate=a.f("drhodt");
  w.box.each(0,[&](const int*,int p,int q) {
    if (g.flag[p]!=1) return;
    const double v=g.volume[p], delta=(double(g.density[p])-old[p])/g.dt;
    if (!open[q]) {
      ++terms[4];
      for (float k:w.conductance[q].link) if (k!=0.f) ++terms[5];
      terms[6]+=v*(std::abs(delta)+std::abs(rate[p])+std::abs(w.rows[q].rhs))
               +std::abs(a.liquid->mass_kg_s[q]);
      return;
    }
    terms[0]+=v*rate[p];
    terms[1]+=v*delta;
    terms[2]+=v*centered_density(g.density[p],old[p]);
    terms[3]+=v*std::abs(delta-rate[p]);
  });
  if (MPI_Allreduce(MPI_IN_PLACE,terms,7,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS) return false;
  if (!a.rank) std::printf("INVENTORY aux_kg_s=%.12g carrier_kg_s=%.12g midpoint_kg=%.12g "
      "gap_L1_kg_s=%.12g isolated=%.0f unresolved_links=%.0f isolated_load=%.12g\n",
      terms[0],terms[1],terms[2],terms[3],terms[4],terms[5],terms[6]);
  if (!(terms[2]>0.) || terms[5]!=0. || terms[6]!=0.) return false;
  // Among corrections with the prescribed integral minimize
  // sum_i V_i * correction_i^2 / rho_mid_i. Local fluctuations still
  // use the auxiliary field. This is not pointwise carrier continuity.
  const double lambda=(terms[1]-terms[0])/terms[2];
  if (!std::isfinite(lambda)) return false;
  a.auxiliary_storage=terms[0];
  w.box.each(0,[&](const int*,int p,int q) {
    if (!open[q]) return;
    const float previous=rate[p];
    rate[p]=float(previous+lambda*centered_density(g.density[p],old[p]));
    w.rows[q].rhs-=rate[p]-previous;
  });
  w.storage_ready=true;
  return true;
}

}  // namespace

bool balance_outlet(CoastBlock& a,FlowWork& work,const PredictorBoundary& bc,
                    const CorrectionGrid& g,float* const* flux) {
  if (a.carrier_balance && !work.storage_ready && !constrain_storage(a,work,bc,g))
    return false;
  double sums[3]{};
  work.box.each(0,[&](const int*,int p,int q) {
    if (g.flag[p]) sums[0]+=double(work.rows[q].rhs)*g.volume[p];
  });
  auto outlets=[&](auto apply) {
    bc.faces<true>([&](int f,int,int p,int q,int mark) {
      if (mark!=-2 || !g.flag[p]) return;
      float& mass=flux[f/2][f%2 ? q : p];
      apply(p,mass,f%2 ? -1.f : 1.f);
    });
  };
  outlets([&](int,float m,float sign) {sums[1]-=sign*m; sums[2]+=std::max(0.f,sign*m);});
  if (MPI_Allreduce(MPI_IN_PLACE,sums,3,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
      !(sums[1]>1.e-25)) return false;
  const double factor=1.+sums[0]/sums[1];
  if (!(factor>0.) || !std::isfinite(factor)) return false;
  outlets([&](int p,float& mass,float sign) {
    const float corrected=float(factor*mass);
    work.rows[work.compact(p)].rhs+=(corrected-mass)/g.volume[p]*sign;
    mass=corrected;
  });
  if (!a.rank) std::printf("OUTLET predicted_kg_s=%.12g balance_kg_s=%.12g factor=%.12g "
                           "reverse_kg_s=%.12g\n",sums[1],sums[0],factor,sums[2]*factor);
  return true;
}

}  // namespace hundun::detail
#endif
