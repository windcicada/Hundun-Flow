// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "data_case_hash_detail.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <type_traits>

namespace hundun::detail {
namespace {
PlanFingerprint digest(const std::string& text) {
  case_input::Hash64 h;
  h.text(text);
  return h.finish();
}
}

void GasHierarchy::observe_spray(spray::Observer& sink) const {
  for(const auto& drop:spray.parcels)
    sink.parcel({drop.state,drop.deformation,drop.rate,static_cast<std::int64_t>(drop.generation),
                 locate(drop).level,input.amr.spray.liquid_h(drop.state.temperature_k)});
  // Every rank advances the same deterministic counters. Emit each only once.
  if(!run.rank)
    for(std::size_t i=0;i<spray.counters.size();++i) {
      const auto& spec=input.amr.spray.injectors[i];
      const auto& state=spray.counters[i];
      sink.injector({spec.injector_id,state.next_ordinal,spec.represented_mass_per_parcel_kg,
                     spec.mass_flow_rate_kg_per_s,state.residual_mass_kg});
    }
}

std::string GasHierarchy::spray_archive(std::uint64_t step,double time) const {
  std::ostringstream text;
  text<<std::setprecision(17);
  constexpr char sep=' ';
  text<<input.identity<<' '<<step<<' '<<time<<' '<<run.rank<<' '<<spray.parcels.size()
      <<' '<<spray.processed<<' '<<spray.split<<' '<<spray.terminal
      <<' '<<spray.injected<<' '<<spray.departed<<' '<<spray.migrated<<'\n';
  if(!run.rank && !spray.counters.empty()) {
    text<<"injectors "<<spray.counters.size()<<'\n';
    for(std::size_t i=0;i<spray.counters.size();++i) {
      const auto& state=spray.counters[i];
      text<<input.amr.spray.injectors[i].injector_id<<' '<<state.residual_mass_kg<<' '
          <<state.next_ordinal<<'\n';
    }
  }
  for(const auto& row:spray.log) {
    for(double v:row) text<<v<<' ';
    text<<'\n';
  }
  for(const auto& drop:spray.parcels) {
    const auto& p=drop.state;
    text<<p.id.high<<sep<<p.id.low<<sep<<p.age_s<<sep<<p.temperature_k<<sep
        <<p.droplet_diameter_m<<sep<<p.droplet_mass_kg<<sep<<p.multiplicity;
    for(double x:p.position_m) text<<sep<<x;
    for(double u:p.velocity_m_per_s) text<<sep<<u;
    text<<sep<<drop.deformation<<sep<<drop.rate<<sep<<drop.generation;
    text<<'\n';
  }
  auto payload=text.str();
  return std::to_string(digest(payload))+"\n"+payload;
}

bool GasHierarchy::spray_read(const std::filesystem::path& path,int ranks,
                               std::uint64_t step,double time) {
  const auto& injectors=input.amr.spray.injectors;
  spray.counters.resize(injectors.size());
  auto read_rank=[&](int rank) {
    std::ifstream file(path/("liquid_"+std::to_string(rank)),std::ios::binary);
    PlanFingerprint check{},id{};
    if(!(file>>check) || file.get()!='\n') return false;
    const std::string bytes{std::istreambuf_iterator<char>(file),{}};
    if(check!=digest(bytes)) return false;
    std::istringstream text(bytes);
    std::uint64_t mark{};
    double when{};
    int owner{};
    std::size_t count{};
    DropState part;
    if(!(text>>id>>mark>>when>>owner>>count>>part.processed>>part.split>>part.terminal
             >>part.injected>>part.departed>>part.migrated) || id!=input.identity ||
       mark!=step || when!=time || owner!=rank) return false;
    if(!rank && !injectors.empty()) {
      std::string label;
      std::size_t size{};
      if(!(text>>label>>size) || label!="injectors" || size!=injectors.size()) return false;
      for(std::size_t i=0;i<size;++i) {
        auto& state=spray.counters[i];
        std::uint64_t key{};
        if(!(text>>key>>state.residual_mass_kg>>state.next_ordinal) ||
           key!=injectors[i].injector_id ||
           !spray::detail::injection_interval(injectors[i],state,step,0.,0).succeeded())
          return false;
      }
    }
    spray.processed+=part.processed;
    spray.split+=part.split;
    spray.terminal+=part.terminal;
    spray.injected+=part.injected;
    spray.departed+=part.departed;
    spray.migrated+=part.migrated;
    for(auto& row:spray.log) for(double& v:row) {
      double amount;
      if(!(text>>amount) || !std::isfinite(amount)) return false;
      v+=amount;
    }
    const auto& cfg=input.amr.spray;
    for(std::size_t j=0;j<count;++j) {
      GasDrop drop;
      auto& p=drop.state;
      p.liquid_material_fingerprint=cfg.material();
      if(!(text>>p.id.high>>p.id.low>>p.age_s>>p.temperature_k>>p.droplet_diameter_m
               >>p.droplet_mass_kg>>p.multiplicity)) return false;
      for(double& x:p.position_m) text>>x;
      for(double& u:p.velocity_m_per_s) text>>u;
      if(!(text>>drop.deformation>>drop.rate>>drop.generation) ||
         !std::isfinite(drop.deformation+drop.rate) ||
         (cfg.heat && (p.temperature_k<cfg.minimum_k || p.temperature_k>cfg.maximum_k)) ||
         std::abs(cfg.mass(p.droplet_diameter_m)-p.droplet_mass_kg)>1.e-10*p.droplet_mass_kg ||
         spray::validate_parcel_state(p)!=spray::ParcelStateStatus::success) return false;
      spray.parcels.push_back(drop);
    }
    text>>std::ws;
    return text.eof();
  };
  int failed{};
  for(int rank=run.rank;rank<ranks;rank+=run.size) if(!read_rank(rank)) failed=1;
  ax::ParallelDescriptor::ReduceIntMax(failed);
  if(failed) return false;
  // Only the old rank-zero file contains the common injector clocks.
  // Its reader is rank zero even when the number of readers changes.
  static_assert(std::is_trivially_copyable_v<spray::detail::InjectorCommittedState>);
  if(!injectors.empty() && MPI_Bcast(spray.counters.data(),
      int(injectors.size()*sizeof(spray.counters[0])),MPI_BYTE,0,run.comm)!=MPI_SUCCESS)
    return false;
  const auto migrations=spray.migrated;
  const bool ok=relocate(spray);
  spray.migrated=migrations; // restoring a partition is not a physical crossing
  return ok;
}

void GasHierarchy::spray_report(std::vector<double>& source,std::string& totals,
                                 std::string& elements,const std::vector<double>& sums,
                                 std::uint64_t step,double time) const {
  const auto& cfg=input.amr.spray;
  std::array<DropBalance,6> b{};
  std::copy(spray.log.begin(),spray.log.end(),b.begin());
  double counts[]{double(spray.parcels.size()),double(spray.processed),double(spray.split),
                  double(spray.terminal),double(spray.injected),double(spray.departed),
                  double(spray.migrated),0.};
  for(const auto& p:spray.parcels) {
    const auto u=cfg.totals(p);
    for(int j=0;j<5;++j) b[5][j]+=u[j];
    counts[7]+=locate(p).level==1;
  }
  for(auto& row:b) ax::ParallelDescriptor::ReduceRealSum(row.data(),5);
  ax::ParallelDescriptor::ReduceRealSum(counts,8);
  if(cfg.tab && cfg.film && run.trace) {
    const auto& b=spray.conversion;
    double work[]={double(b.event_count),b.surface_increase_j,b.bulk_kinetic_increase_j,
                   b.deformation_consumed_j,b.residual_j};
    ax::ParallelDescriptor::ReduceRealSum(work,5);
    if(!run.rank && work[0]>0.)
      std::fprintf(stderr,"AMR breakup step=%llu events=%.0f surface_J=%.16g kinetic_J=%.16g "
                   "deformation_J=%.16g residual_J=%.16g\n",
                   static_cast<unsigned long long>(step),work[0],work[1],work[2],work[3],work[4]);
  }
  if(run.rank) return;
  source.resize(width);
  for(int k=0;k<5;++k) source[k]=b[4][k];
  if(cfg.vapor+5<width) source[5+cfg.vapor]=source[0];
  auto gas=[&](int k){return sums[k]-sums[width+k]-sums[2*width+k];};
  auto liquid=[&](int k){return b[5][k]-b[0][k]-b[1][k]+b[2][k]-b[3][k];};
  std::ostringstream line;
  line<<std::setprecision(17);
  for(int k=0;k<5;++k) {
    line<<step<<','<<time<<','<<gas_fields[k].name;
    for(auto& row:b) line<<','<<row[k];
    line<<','<<liquid(k)+source[k]<<','<<liquid(k)+gas(k);
    for(auto x:counts) line<<','<<x;
    line<<'\n';
  }
  totals=line.str();
  // Infer the dependent gas species from actual carrier mass. Chemical
  // production is intentionally retained in this independent element sum.
  double closure=gas(0);
  for(int j=5;j<width;++j) closure-=gas(j);
  const auto& mass=input.mechanism.elements();
  std::ostringstream out;
  out<<std::setprecision(17);
  const int ns=width-4;
  for(int start=0;start<int(mass.size());start+=ns) {
    double error=mass[start+cfg.vapor]*liquid(0)+mass[start+ns-1]*closure;
    for(int j=0;j<ns-1;++j) error+=mass[start+j]*gas(j+5);
    out<<step<<','<<time<<','<<start/ns<<','<<error<<'\n';
  }
  elements=out.str();
}
}  // namespace hundun::detail
