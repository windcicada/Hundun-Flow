// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "io_case_json_detail.hpp"

#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace hundun::detail {
bool read_streams(yyjson_val* obj,GasCase& c) {
  using namespace case_input;
  auto& plan=c.amr;
  if(!object_has_exact_keys(obj,{"regions"}) || plan.refine || plan.interval || plan.pdf.fields ||
     !c.areas.empty() || plan.spray.vapor>=0 || plan.orifice.last || c.control.scheme!=GasScheme::muscl ||
     c.grid.transport || c.grid.reaction || c.control.limiter_length>0.) return false;
  const auto n=c.mesh.exact_cells;
  const int counts[]{n.x,n.y,n.z};
  for(int d=0;d<3;++d)
    if(counts[d]>1 && c.grid.boundary[d]!=GasBoundary::periodic) return false;
  auto* ids=yyjson_obj_get(obj,"regions");
  if(!yyjson_is_arr(ids) || yyjson_arr_size(ids)!=c.regions.size()) return false;
  std::vector<double> y(c.names.size()-1);
  for(std::size_t k=0;k<c.regions.size();++k) {
    auto* id=yyjson_arr_get(ids,k);
    if(!yyjson_is_uint(id) || yyjson_get_uint(id)>1) return false;
    auto& v=c.regions[k];
    v.stream=unsigned(yyjson_get_uint(id));
    auto& f=plan.feed[v.stream];
    GasRecovery q{};
    q.primitive.fractions={y.data(),y.size()};
    if(!c.gas.recover(v.state,q)) return false;
    if(f.gas_constant) {
      for(std::size_t j=0;j<y.size();++j)
        if(std::abs(f.y[j]-y[j])>2.e-14) return false;
      continue;
    }
    f.y=y;
    double h{},cp{};
    const double t=q.primitive.temperature_k;
    if(!c.gas.thermo().mixture_enthalpy(t,{y.data(),y.size()},h,cp,f.gas_constant) ||
       !(cp>f.gas_constant && f.gas_constant>0.)) return false;
    f.cv=cp-f.gas_constant;
    f.offset=h-cp*t;
  }
  plan.kapila=plan.feed[0].gas_constant>0. && plan.feed[1].gas_constant>0.;
  return plan.kapila;
}

std::string GasHierarchy::stream_rows(std::uint64_t step,double time) const {
  constexpr int slots=7; // p, velocity vector, temperatures and mixture composition
  double lo[slots]{},hi[slots]{},sums[4]{},defect[2]{};
  std::fill_n(lo,slots,std::numeric_limits<double>::max());
  std::fill_n(hi,slots,-std::numeric_limits<double>::max());
  std::vector<double> y(width-5);
  int failure{};
  for(int l=0;l<=finestLevel();++l) {
    const bool masked=l<finestLevel();
    for(ax::MFIter m(levels[l].state);m.isValid();++m) {
      const auto a=levels[l].state.const_array(m);
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      const auto v=block_view(m.validbox(),m.fabbox(),Geom(l)).volume();
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        GasFace q{};
        StreamState s{};
        if(!stream_state(a,it(),{y.data(),y.size()},q,s)) {failure=1;break;}
        const auto sample=[&](int k,double x) {
          lo[k]=std::min(lo[k],x);
          hi[k]=std::max(hi[k],x);
        };
        sample(0,q.pressure_pa);
        sample(1,q.velocity.x);
        sample(2,q.velocity.y);
        sample(3,q.velocity.z);
        for(int j=0;j<2;++j) {
          sums[j]+=v*s.mass[j];
          sums[j+2]+=v*s.volume[j];
          if(s.volume[j]) sample(j+4,s.temp[j]);
        }
        double sum{};
        for(double x:y) {sample(6,x);sum+=x;}
        sample(6,1.-sum);
        defect[0]=std::max(defect[0],std::abs(s.mass[0]+s.mass[1]-q.density));
        defect[1]=std::max(defect[1],std::abs(s.volume[0]+s.volume[1]-1.));
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failure);
  if(failure) return {};
  ax::ParallelDescriptor::ReduceRealSum(sums,4);
  ax::ParallelDescriptor::ReduceRealMin(lo,slots);
  ax::ParallelDescriptor::ReduceRealMax(hi,slots);
  ax::ParallelDescriptor::ReduceRealMax(defect,2);
  std::ostringstream out;
  out<<std::setprecision(17)<<step<<','<<time;
  for(int j=0;j<slots;++j) {
    if(hi[j]<lo[j]) out<<",,";
    else out<<','<<lo[j]<<','<<hi[j];
  }
  for(double x:sums) out<<','<<x;
  for(double x:defect) out<<','<<x;
  out<<'\n';
  return out.str();
}

}  // namespace hundun::detail
