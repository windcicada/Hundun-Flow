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

bool check_inventory(CoastBlock& a, FlowWork& w,const PredictorBoundary& bc,
                       const CorrectionGrid& g) {
  std::vector<float> open(w.rows.size());
  if (!connected(a,w,bc,g,open)) return false;
  double terms[7]{};
  const float* old=a.f("rhold");
  const float* rate=a.f("drhodt");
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
  w.topology_checked=true;
  return true;
}

}  // namespace

bool balance_outlet(CoastBlock& a,FlowWork& work,const PredictorBoundary& bc,
                    const CorrectionGrid& g,float* const* flux) {
  if (!work.topology_checked && !check_inventory(a,work,bc,g))
    return false;
  double sums[5]{};
  const auto* old=a.f("rhold");
  work.box.each(0,[&](const int*,int p,int q) {
    if (!g.flag[p]) return;
    sums[0]+=double(work.rows[q].rhs)*g.volume[p];
    sums[3]+=(double(g.density[p])-old[p])*g.volume[p]/g.dt;
    sums[4]-=a.liquid->mass_kg_s[q];
  });
  auto outlets=[&](auto apply) {
    bc.faces<true>([&](int f,int,int p,int q,int mark) {
      if (mark!=-2 || !g.flag[p]) return;
      float& mass=flux[f/2][f%2 ? q : p];
      apply(p,mass,f%2 ? -1.f : 1.f);
    });
  };
  outlets([&](int,float m,float sign) {sums[1]-=sign*m; sums[2]+=std::max(0.f,sign*m);});
  if (MPI_Allreduce(MPI_IN_PLACE,sums,5,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
      !(sums[1]+sums[2]>1.e-25)) return false;
  // Only outgoing faces can accommodate the Neumann compatibility
  // correction. Keep any incoming stream and its transported state intact.
  const double factor=1.+sums[0]/(sums[1]+sums[2]);
  if (!(factor>0.) || !std::isfinite(factor)) return false;
  outlets([&](int p,float& mass,float sign) {
    if (sign*mass>=0.f) return;
    const float corrected=float(factor*mass);
    work.rows[work.compact(p)].rhs+=(corrected-mass)/g.volume[p]*sign;
    mass=corrected;
  });
  if (!a.rank) std::printf("OUTLET predicted_kg_s=%.12g balance_kg_s=%.12g factor=%.12g "
                           "reverse_kg_s=%.12g storage_kg_s=%.12g source_kg_s=%.12g\n",
                           sums[1],sums[0],factor,sums[2],sums[3],sums[4]);
  return true;
}

// The spray projection transports midpoint density with the new velocity.
// Solving a two-endpoint average for the ghost instead would reflect the
// previous normal error into the next step with unit amplitude.
bool commit_outlet(CoastBlock& a,FlowWork& work,const PredictorBoundary& bc,
                   const CorrectionGrid& g,float* const* flux,bool trace) {
  const auto* old=a.f("fold");
  auto* f=a.f("f");
  const auto* mid=a.f("rhobar");
  const auto* initial=a.f("rhold");
  using Views=CorrectionGrid::Views;
  const Views past{old,old+a.n,old+2*a.n},current{f,f+a.n,f+2*a.n};
  const Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  work.outlet.clear();
  double stats[7]{};
  bool valid=true;
  bc.faces([&](int side,int,int p,int q,int mark) {
    if (mark!=-2 || g.flag[p]!=1) return;
    const bool low=q<p;
    const int d=side/2,b=low?p:q,l=b-g.stride[d];
    const int j=g.stride[(d+1)%3],k=g.stride[(d+2)%3];
    CorrectionGrid::Vector x{},y{};
    for (int i=0;i<3;++i) {
      const auto* v=vertex[i]+l;
      x[i]=.5f*((v[0]-v[-j])+(v[-k]-v[-j-k]));
      y[i]=.5f*((v[0]-v[-k])+(v[-j]-v[-j-k]));
    }
    const auto area=CorrectionGrid::cross(x,y);
    const double weight=low ? g.weight[d][l] : 1.f-g.weight[d][l];
    const double den=weight*g.interpolate(d,l,mid)*MomentumState::dot(area,area);
    if (!(den>0.) || !std::isfinite(den)) { valid=false; return; }
    const double target=flux[d][b];
    const double before=g.predict(d,l,vertex,current,current,mid).mass;
    const double scale=(target-before)/den;
    FlowWork::OutletShift shift{q,{}};
    for (int i=0;i<3;++i) {
      auto& v=f[q+i*a.n];
      const float prior=v;
      v=float(prior+scale*area[i]);
      shift.velocity[i]=v-prior;
    }
    work.outlet.push_back(shift);
    const double after=g.predict(d,l,vertex,current,current,mid).mass;
    if (!std::isfinite(after)) valid=false;
    if (!trace) return;
    const double sign=low?-1.:1.;
    stats[0]+=sign*target;
    stats[1]+=sign*before;
    stats[2]+=sign*after;
    stats[3]+=std::abs(after-target);
    stats[4]+=sign*g.predict(d,l,vertex,current,current,g.density).mass;
    stats[5]+=std::min(0.,sign*after);
    stats[6]+=sign*g.predict(d,l,vertex,past,past,initial).mass;
  });
  if (a.minimum(valid?1.f:0.f)==0.f) return false;
  if (trace) {
    MPI_Allreduce(MPI_IN_PLACE,stats,7,MPI_DOUBLE,MPI_SUM,a.comm);
    if (!a.rank) std::printf("OUTLET_STATE mass_kg_s=%.12g before=%.12g centered=%.12g "
        "L1=%.12g end=%.12g reverse=%.12g start=%.12g velocity=end density=mid\n",stats[0],stats[1],stats[2],
        stats[3],stats[4],stats[5],stats[6]);
  }
  return true;
}

}  // namespace hundun::detail
#endif
