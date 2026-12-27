// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_coast_spray_detail.hpp"
#include "io_gas_detail.hpp"
#include <cstdio>
#include <cstring>
#include <iterator>

namespace hundun::detail {
namespace {
namespace fs=std::filesystem;
using case_input::Hash64;

// Hash the actual records, never allocator metadata or padding. Bind both
// particle files to their gas partition via a field in the gas checkpoint.
std::uint64_t spray_id(const CoastSprayState& s) {
  Hash64 h;
  const auto array=[&](const auto& v) {
    h.integer(v.size());
    h.bytes(v.data(),v.size()*sizeof(v[0]));
  };
  array(s.heat_w);
  array(s.mass_kg_s);
  for (const auto& force:s.force_n) array(force);
  h.integer(s.injected);
  h.integer(s.added);
  h.real(s.excess_kg);
  array(s.daughters);
  array(s.offsets);
  array(s.part);
  array(s.index);
  array(s.cell);
  array(s.position_m);
  array(s.removed);
  const auto& source=s.history;
  h.integer(source.rank);
  h.integer(source.step);
  h.integer(source.spray_step);
  h.integer(int(source.fixed_injection));
  h.integer(int(source.initialized));
  h.real(source.injection_kg_s);
  h.real(source.relaxation_s);
  array(source.dfdv);
  return h.finish();
}

// This continuation is paired with the original import. The latter supplies
// geometry, injection tables, thermochemistry and controls on every launch.
std::uint64_t original_id(const CoastBlock& a,const CoastCase& input,
                          const SprayRun& run,const CaseConfig& c) {
  Hash64 h;
  h.text(a.restart_kind());
  h.real(c.time);
  h.integer(c.step);
  h.integer(c.sweeps);
  h.integer(a.rank);
  h.integer(input.ranks);
  h.integer(run.seed);
  h.real(run.pressure);
  for (const auto& name:a.pdf.names) h.text(name);
  for (const auto& file:{input.input,input.boundary,input.root/"spray.d",
                         input.fuel/"chemistry.d",input.fuel/"therm.d"}) {
    std::ifstream stream(file,std::ios::binary);
    if (!stream) throw std::runtime_error("missing spray input "+file.string());
    h.text(std::string(std::istreambuf_iterator<char>(stream),{}));
    if (stream.bad()) throw std::runtime_error("cannot read spray input "+file.string());
  }
  for (const auto& point:run.injection.ring) {
    h.integer(point.rank);
    h.integer(point.cell);
    for (float x:point.position_m) h.real(x);
  }
  for (const auto& transfer:run.layout.transfers) {
    for (int v:{transfer.depth,transfer.kind,transfer.source,transfer.target}) h.integer(v);
    for (int v:transfer.send) h.integer(v);
    for (int v:transfer.receive) h.integer(v);
  }
  for (auto key:{"x","y","z","xv","yv","zv","ajc","imbflag","imbmark","imbnormx","imbnormy",
                 "imbnormz","imb_wall_dist","ibs","ibn","ibw","ibe","ibl","ibr","tol","icycl"}) {
    if (!a.has(key)) continue;
    const auto& field=a.arrays.at(key);
    h.text(key);
    h.bytes(field.shape.data(),sizeof(field.shape));
    std::visit([&](const auto& v){h.bytes(v.data(),v.size()*sizeof(v[0]));},field.values);
  }
  h.integer(coast_state_id(a));
  h.integer(spray_id(run.state));
  return h.finish();
}

// Register only on restore or after the first completed step. Before that
// the absence of kappa selects the imported, cold TCR initialization.
void bind_history(CoastBlock& a,bool restoring) {
  const auto field=[&](const char* name,auto type,int count,bool metadata=false) {
    using T=decltype(type);
    if (!a.has(name) && (restoring || metadata)) a.arrays[name].allocate<T>(count);
    const auto& values=std::get<std::vector<T>>(a.arrays.at(name).values);
    if (values.size()!=std::size_t(count)) throw std::runtime_error("spray history extent "+std::string(name));
    a.saved.emplace_back(name);
  };
  field("spray_time",float{},1,true);
  field("parcel_stream",int{},coast_drops::ParcelStream::words,true);
  field("spray_digest",int{},2,true);
  for (auto name:{"kappa","tcr_cd","tcr_beta"}) field(name,float{},8*a.n);
  field("tcr_kappa",float{},a.n);
  field("age_tcr",float{},1);
  field("mean_tcr",float{},6*a.n);
  field("last_channel",float{},2*a.n);
  if (a.acoustic) {
    field("acoustic_mass",double{},a.n);
    field("acoustic_h",double{},4*a.n);
    if (!a.radiation_outlet) field("acoustic_out",float{},a.n);
  }
  for (auto key:{"fold","rhold","pold","rhobar","tvd","rnorm","visc","fsc2","prev_rdot",
                 "heat_fg","sumn","cou","diffnum","pec"}) {
    if (!a.has(key)) throw std::runtime_error("missing spray history "+std::string(key));
    a.saved.emplace_back(key);
  }
  std::sort(a.saved.begin(),a.saved.end());
  a.saved.erase(std::unique(a.saved.begin(),a.saved.end()),a.saved.end());
}
} // namespace

void SprayRun::history(CoastBlock& a,const ApplicationRunOptions& options,
                       CoastArchive& archive,CaseConfig& c) {
  c.identity=original_id(a,archive.input,*this,c);
  const auto& source=options.restart_directory;
  if (source.empty()) return;
  const auto initial=c;
  bind_history(a,true);
  read_coast_manifest(a,source,c);
  if (!stream || c.expected_case!=c.identity || c.step<=initial.step || c.time<initial.time)
    throw std::runtime_error("spray checkpoint does not match original deck, import or clock");
  const auto dir=fs::is_regular_file(source) ? source.parent_path() : source;
  const auto step=std::to_string(c.step);
  const auto file=dir/("state"+step+a.suffix());
  // Physical-only generations remain readable. The manifest digest covers
  // every record, so a truncated statistics record cannot pass as legacy.
  if (archive.input.turbstat || archive.input.probe) {
    std::uintmax_t bytes=0;
    for (const auto& key:a.saved)
      std::visit([&](const auto& v){bytes+=80+v.size()*sizeof(v[0]);},a.arrays.at(key).values);
    if (fs::file_size(file)>bytes) {
      CoastSamples::bind(a,archive.input);
      std::sort(a.saved.begin(),a.saved.end());
    }
  }
  restore_gas(a,file);
  if (coast_state_id(a)!=c.expected_state)
    throw std::runtime_error("spray carrier checkpoint partition digest mismatch");
  a.dt=*a.f("dtim");
  if (*a.i("istep")!=c.step || *a.i("niter")!=c.sweeps || *a.f("spray_time")!=c.time ||
      !(a.dt>0 && std::isfinite(a.dt)) || !(*a.f("age_tcr")>0 && std::isfinite(*a.f("age_tcr"))) ||
      !stream->restore(a.i("parcel_stream")))
    throw std::runtime_error("spray carrier, mixing or random history mismatch");
  auto next=read_coast_spray(dir/("spray."+step),a.rank,archive.layout,{c.step,c.time,a.dt});
  const auto digest=spray_id(next);
  static_assert(sizeof(digest)==2*sizeof(int));
  if (std::memcmp(&digest,a.i("spray_digest"),sizeof digest) ||
      next.history.spray_step-state.history.spray_step!=c.step-initial.step ||
      options.steps>std::uint64_t(INT32_MAX-std::max(c.step,next.history.spray_step)))
    throw std::runtime_error("inconsistent spray checkpoint or parcel clock");
  CoastSprayMap checked;
  map_coast_spray(archive.layout,*gas,injection,next,checked);
  state=std::move(next);
  archive.initial=c.step;
}

bool SprayRun::save(CoastBlock& a,const CoastRestartLayout& restart,const CaseConfig& c,
                    const fs::path& output,bool trace_only) const {
  const auto dir=output/("spray."+std::to_string(c.step));
  const auto stage=fs::path(dir.string()+".writing");
  const auto collective=[&](auto action) {
    bool ok=true;
    try { action(); }
    catch (const std::exception& e) {
      std::fprintf(stderr,"spray checkpoint rank=%d %s\n",a.rank,e.what());
      ok=false;
    }
    return a.minimum(ok ? 1.f : 0.f)>0;
  };
  if (!collective([&] {
    if (!c.identity || !stream || state.history.step!=c.step || *a.i("istep")!=c.step)
      throw std::runtime_error("uncommitted spray step");
    bind_history(a,false);
    *a.f("spray_time")=c.time;
    stream->save(a.i("parcel_stream"));
    const auto digest=spray_id(state);
    std::memcpy(a.i("spray_digest"),&digest,sizeof digest);
    if (!trace_only && !a.rank && (fs::exists(dir) || !fs::create_directory(stage)))
      throw std::runtime_error("spray checkpoint generation already exists");
  })) return false;
  if (trace_only) {
    int ranks{};
    MPI_Comm_size(a.comm,&ranks);
    const std::uint64_t pair[]={c.identity,coast_state_id(a)};
    std::vector<std::uint64_t> records(a.rank ? 0 : 2*ranks);
    if (MPI_Gather(pair,2,MPI_UINT64_T,records.data(),2,MPI_UINT64_T,0,a.comm)!=MPI_SUCCESS)
      return false;
    if (!a.rank) for (int r=0;r<ranks;++r)
      std::printf("SPRAY_HISTORY step=%d rank=%d case=%llu state=%llu\n",c.step,r,
          static_cast<unsigned long long>(records[2*r]),static_cast<unsigned long long>(records[2*r+1]));
    return true;
  }
  if (!collective([&] {
    write_coast_spray(stage,a.rank,restart,{c.step,c.time,a.dt},state);
  }) || !collective([&] { if (!a.rank) fs::rename(stage,dir); })) return false;
  // Publish the manifest only after all particle and gas partitions exist.
  if (!checkpoint(a,output,c)) return false;
  if (!a.rank) std::printf("SPRAY_CHECKPOINT step=%d liquid_step=%d kind=%s\n",
                            c.step,state.history.spray_step,a.manifest_kind());
  return true;
}
} // namespace hundun::detail
#endif
