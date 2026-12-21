// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_step_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include <iomanip>
#include <type_traits>

namespace hundun::detail {

extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;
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
    if (!(restart>>id>>x>>z>>c.step>>c.time>>sweeps) || id!="coast-jl4-iem" ||
        x!=a.blocks_x || z!=a.blocks_z || sweeps!=c.sweeps)
      throw std::runtime_error("incompatible COAST checkpoint");
}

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
  const bool resume=!options.restart_directory.empty();
  auto source=resume ? options.restart_directory : root;
  if (resume) {
    read_coast_manifest(a,source,c);
    if (std::filesystem::is_regular_file(source)) source=source.parent_path();
  }
  if (c.step<0 || options.steps>std::uint64_t(INT32_MAX-c.step) || !(c.time>=0))
    throw std::runtime_error("time range");
  a.load(root/("grid"+a.suffix()),false);
  a.load(source/("state"+std::to_string(c.step)+a.suffix()),true);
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

bool checkpoint(CoastBlock& a,const Path& dir,const CaseConfig& c) {
  const auto path=dir/("state"+std::to_string(c.step)+a.suffix());
  bool ok=true;
  try { a.write(path); } catch (...) { ok=false; }
  if (a.minimum(ok)==0.f) return false;
  if (!a.rank) {
    const Path record=dir/("coast."+std::to_string(c.step));
    std::ofstream commit(dir/"coast.writing");
    commit<<"coast-jl4-iem "<<a.blocks_x<<' '<<a.blocks_z<<' '<<c.step<<' '
          <<std::setprecision(9)<<c.time<<' '<<c.sweeps<<'\n';
    commit.close();
    std::error_code error;
    if (commit) std::filesystem::rename(dir/"coast.writing",record,error);
    if (commit && !error) std::filesystem::copy_file(record,dir/"coast.pending",error);
    if (commit && !error) std::filesystem::rename(dir/"coast.pending",dir/"coast.restart",error);
    ok=commit && !error;
  }
  return a.minimum(ok)!=0.f;
}

}  // namespace hundun::detail
#endif
