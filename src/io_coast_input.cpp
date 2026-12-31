// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_step_detail.hpp"
#include "chem_coast_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include <cmath>
#include <iomanip>
#include <type_traits>

namespace hundun::detail {

#ifndef HUNDUN_CUDA_RUNNER
extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;
#endif
using Path=std::filesystem::path;

void read_coast_manifest(CoastBlock& a,Path source,CaseConfig& c) {
    Path manifest=source/"coast.restart";
    if (std::filesystem::is_regular_file(source)) {
      manifest=source;
      source=manifest.parent_path();
    }
    std::ifstream restart(manifest);
    int x{},z{},sweeps{};
    std::string id;
    if (!(restart>>id>>x>>z>>c.step>>c.time>>sweeps) ||
        (id!=a.manifest_kind() && !((a.isentropic_outlet || a.conservative_pdf) && id==a.restart_kind())) ||
        x!=a.blocks_x || z!=a.blocks_z || sweeps!=c.sweeps)
      throw std::runtime_error("incompatible COAST checkpoint");
    if (id!=a.manifest_kind() && !a.rank)
      std::printf("%s source=%s destination=%s step=%d\n",
                  a.conservative_pdf ? "PDF_TRANSFER" : "OUTLET_TRANSFER",
                  id.c_str(),a.manifest_kind(),c.step);
    if (restart>>std::ws && !restart.eof() && restart.peek()!='T') {
      // The spray deck uses directed Decomp ranges, not Cartesian slabs.
      int partitions=x*z;
      if (a.liquid) MPI_Comm_size(a.comm,&partitions);
      for (int k=0;k<partitions;++k) {
        int r;
        std::uint64_t grid,state;
        if (!(restart>>r>>grid>>state) || r!=k || !grid)
          throw std::runtime_error("invalid native partition inventory");
        if (r==a.rank) { c.expected_case=grid; c.expected_state=state; }
      }
    }
    restart>>std::ws;
    if (a.cpu_reaction) a.activation.restore(restart,CoastActivation::Origin::native);
    else if (!restart.eof()) throw std::runtime_error("CPU temperature checkpoint on an unsupported device");
    if (a.variable_gas || a.liquid) {
      if (!c.expected_case || !c.expected_state || !restart.eof() || c.step<0 ||
          !std::isfinite(c.time) || c.time<0.f)
        throw std::runtime_error("invalid material checkpoint clock or partition inventory");
    }
}

#ifndef HUNDUN_CUDA_RUNNER
void read_coast_case(CoastBlock& a, const ApplicationRunOptions& options,
               CaseConfig& c, ReactingModel& model) {
  const auto& root=options.case_root;
  std::ifstream config(root/"coast.in");
  std::string kind;
  float rate{},temp{},pressure{};
  int size{};
  MPI_Comm_size(a.comm,&size);
  const int seeds=random_seed_length();
  if (!(config>>kind>>a.blocks_x>>a.blocks_z>>c.step>>c.time>>c.sweeps>>rate>>temp>>pressure)
      || kind!="coast-jl4-iem" || a.blocks_x<=0 || a.blocks_z<=0
      || a.blocks_x*std::int64_t(a.blocks_z)!=size || seeds!=8 || c.sweeps<1
      || !(rate>0 && temp>0 && pressure>0) || options.initial_state ||
      !options.restart_source_case.empty() || options.end_time!=0 ||
      options.restart_history_policy!=RestartHistoryPolicy::require_compatible ||
      options.restart_storage_compatibility!=RestartStorageCompatibility::strict)
    throw std::runtime_error("unsupported COAST case or run controls");
  // Optional records follow the nine historical coast.in values.
  for (std::string key; config>>key;) {
    if (key.front()=='#' || key.front()=='!') {
      std::getline(config,key);
      continue;
    }
    auto& rule=a.activation;
    if (key=="chemistry.temperature_min_k" && !rule.min_explicit) {
      rule.min_explicit=true;
      config>>rule.range.minimum_k;
    } else if (key=="chemistry.temperature_max_k" && !rule.max_explicit) {
      rule.max_explicit=true;
      config>>rule.range.maximum_k;
    } else throw std::runtime_error("invalid or repeated coast.in key "+key);
    if (!config) throw std::runtime_error("invalid value for "+key);
  }
  if (config.bad() || !a.activation.valid())
    throw std::runtime_error("invalid coast.in reaction temperature interval");
  const bool resume=!options.restart_directory.empty();
  auto source=resume ? options.restart_directory : root;
  if (resume) {
    read_coast_manifest(a,source,c);
    if (c.expected_case) throw std::runtime_error("use the original physical case with this checkpoint");
    if (std::filesystem::is_regular_file(source)) source=source.parent_path();
  }
  if (c.step<0 || options.steps>std::uint64_t(INT32_MAX-c.step) || !(c.time>=0))
    throw std::runtime_error("time range");
  a.load(root/("grid"+a.suffix()),false);
  a.load(source/("state"+std::to_string(c.step)+a.suffix()),true);
  bind_jl(a.pdf,JlSpecies::fields);
  a.prepare(root);
  if (*a.i("istep")!=c.step) throw std::runtime_error("checkpoint step mismatch");
  *a.i("niter")=c.sweeps;
  *a.arrays["inlet_rate"].allocate<float>(1)=rate;
  *a.arrays["inlet_temp"].allocate<float>(1)=temp;
  *a.arrays["inlet_pressure"].allocate<float>(1)=pressure;
  auto& m=model.reactor.mechanism;
  std::ifstream rates(root/"rates.txt");
  for (int i=0;i<7;++i) {
    auto& row=m.species[i];
    rates>>m.weight[i]>>row.weight>>row.split;
    for (auto& x:row.low) rates>>x;
    for (auto& x:row.high) rates>>x;
    if (m.weight[i]!=a.d("wm")[i]) throw std::runtime_error("species order");
    model.reactor.formation[i]=a.d("enth_fg")[i];
  }
  for (auto& r:m.reaction) rates>>r.a>>r.b>>r.ta;
  model.thermal.minimum_temperature=273.15f;
  std::ifstream table(root/"tables");
  table>>model.thermal.gas_constant;
  for (auto& row:model.thermal.table) {
    double w,s;
    table>>row.split>>w;
    for (auto& x:row.high) table>>x;
    table>>s;
    for (auto& x:row.low) table>>x;
    table>>s;
  }
  model.reference_pressure=pressure;
  model.solver={dvode_,1e-8,{},5000};
  // DVODE initializes its tolerances on entry. Its backing array in a
  // cold mesh image has no defined value.
  model.solver.absolute.fill(1.e-14);
  const auto iem=comb::Iem{*a.f("pdf_mix_cd_value")};
  model.mixing=iem.transport(comb::PdfMath::vector);
  model.epsilon=*a.f("uround");
  if (!rates || !table || !model.mixing.supported()) throw std::runtime_error("JL4/IEM data");
}

#endif

bool checkpoint(CoastBlock& a,const Path& dir,const CaseConfig& c) {
  namespace fs=std::filesystem;
  const auto id=std::to_string(c.step);
  const auto name="state"+id+a.suffix();
  const auto staging=dir/("coast.writing."+id);
  const auto record=dir/("coast."+id);
  bool ok=true;
  int size=0;
  MPI_Comm_size(a.comm,&size);
  std::vector<std::uint64_t> meta;
  try {
    if (!a.rank) {
      ok=!fs::exists(record) && fs::create_directory(staging);
      if (c.identity) meta.resize(2*size);
    }
  } catch (...) { ok=false; }
  if (!a.minimum(ok)) return false;
  try {
    if (fs::exists(dir/name)) ok=false;
    else {
      a.write(staging/name);
    }
  } catch (...) { ok=false; }
  if (!a.minimum(ok)) return false;
  if (c.identity) {
    const std::uint64_t pair[]={c.identity,coast_state_id(a)};
    ok=MPI_Gather(pair,2,MPI_UINT64_T,meta.data(),2,MPI_UINT64_T,0,a.comm)==MPI_SUCCESS;
  }
  // The manifest is the commit point. Never truncate an accepted partition.
  try {
    fs::create_hard_link(staging/name,dir/name);
    fs::remove(staging/name);
  } catch (...) { ok=false; }
  if (!a.minimum(ok)) return false;
  if (!a.rank) try {
    std::ofstream commit(staging/"record");
    commit<<a.manifest_kind()<<' '<<a.blocks_x<<' '<<a.blocks_z<<' '<<c.step<<' '
          <<std::setprecision(9)<<c.time<<' '<<c.sweeps<<'\n';
    if (c.identity) for (int r=0;r<size;++r)
      commit<<r<<' '<<meta[2*r]<<' '<<meta[2*r+1]<<'\n';
    if (a.cpu_reaction) a.activation.write(commit);
    commit.close();
    if (!commit) throw std::runtime_error("checkpoint manifest");
    fs::create_hard_link(staging/"record",record);
    fs::rename(staging/"record",dir/"coast.restart");
    fs::remove(staging);
  } catch (...) { ok=false; }
  return a.minimum(ok)!=0.f;
}

}  // namespace hundun::detail
#endif
