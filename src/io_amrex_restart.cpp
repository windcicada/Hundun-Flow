// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "io_output_detail.hpp"
#include "io_reaction_range_detail.hpp"
#include "data_case_hash_detail.hpp"

#include <AMReX_VisMF.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace hundun::detail {
namespace {
namespace fs=std::filesystem;
constexpr Status file_error{StatusCode::io_failure,888U};
constexpr Status bad_archive{StatusCode::invalid_case,889U};

std::string signature(const GasCase& c,bool untagged=false) {
  std::ostringstream s;
  s<<"HUNDUN_AMR_TOTAL_ENERGY "<<(c.grid.reaction && !untagged?2:1)<<" SI "<<c.identity<<' '<<c.gas.thermo().fingerprint()
   <<' '<<int(c.control.wall_flux)<<' '<<c.names.size();
  for(const auto& name:c.names) s<<' '<<std::quoted(name);
  if(c.amr.period_s>0.) s<<" TAG_PERIOD1";
  if(c.amr.pressure) s<<" GKC_PRESSURE1";
  if(c.amr.pdf.fields) s<<" PDF1 "<<c.amr.pdf.fields;
  if(c.amr.spray.vapor>=0) s<<" SPRAY1";
  if(c.amr.orifice.last) s<<" ORIFICE1";
  if(!c.areas.empty()) s<<" DUCT1";
  if(c.amr.kapila) s<<" KAPILA1";
  if(c.amr.thermal_moment) s<<" THERMAL_MOMENT1";
  if(c.amr.thermal_moment && c.amr.pdf.fields) s<<" PDF_CV_MEAN_PRESSURE1";
  return s.str();
}
std::string ledger_name(int rank) {return "account_"+std::to_string(rank);}
std::string pack(const GasLedger& log) {
  std::ostringstream text;
  text<<std::setprecision(17)<<log.last_dt<<' '<<log.retries<<' '<<log.cuts<<' '<<log.failed
      <<' '<<log.shared<<' '<<log.reduced<<' '<<log.contacts<<' '<<log.wall;
  for(const auto* part:{&log.initial,&log.boundary,&log.production,&log.roundoff})
    for(double x:*part) text<<' '<<x;
  return text.str()+"\n";
}
bool read_account(const fs::path& path,int rank,GasLedger& a) {
  std::ifstream in(path/ledger_name(rank));
  in>>a.last_dt>>a.retries>>a.cuts>>a.failed>>a.shared>>a.reduced>>a.contacts>>a.wall;
  if(!(a.last_dt>0. && std::isfinite(a.last_dt))) return false;
  for(auto* part:{&a.initial,&a.boundary,&a.production,&a.roundoff})
    for(double& x:*part) if(!(in>>x) || !std::isfinite(x)) return false;
  return bool(in);
}
// Valid components in global box order, independent of current rank ownership.
std::uint64_t checksum(const ax::MultiFab& state,MPI_Comm comm) {
#ifdef AMREX_USE_GPU
  ax::MultiFab a(state.boxArray(),state.DistributionMap(),state.nComp(),0,
                 ax::MFInfo().SetArena(ax::The_Pinned_Arena()));
  ax::dtoh_memcpy(a,state);
  ax::Gpu::streamSynchronize();
#else
  const auto& a=state;
#endif
  std::uint64_t total{};
  for(ax::MFIter m(a);m.isValid();++m) {
    case_input::Hash64 h;
    const int id=m.index();
    h.bytes(&id,sizeof(id));
    h.bytes(a[m].dataPtr(),std::size_t(m.validbox().numPts())*a.nComp()*sizeof(double));
    total^=h.finish();
  }
  if(ax::ParallelDescriptor::NProcs()>1)
    MPI_Allreduce(MPI_IN_PLACE,&total,1,MPI_UINT64_T,MPI_BXOR,comm);
  return total;
}
}  // namespace

Status GasHierarchy::checkpoint(const fs::path& root,ApplicationRunReport& report) const {
  const auto parent=root/"Restart";
  const auto key="s"+std::to_string(report.accepted_steps);
  const auto path=parent/key,tmp=parent/("."+key+".partial");
  auto* failure=&report.io_failure;
  auto status=output_collective_stage(run.comm,[&]()->Status{
    if(!run.rank) {
      fs::create_directories(parent);
      if(fs::exists(path) || !fs::create_directory(tmp)) return file_error;
      if(run.probes) return save_probes(run,tmp,report);
    }
    return {};
  },failure);
  if(!status) return status;
  std::ostringstream hdr;
  hdr<<signature(input)<<'\n';
  if(input.grid.reaction) hdr<<reaction_io::record(input.reaction)<<'\n';
  hdr<<std::setprecision(17)<<report.accepted_steps<<' '<<report.final_time
     <<' '<<run.size<<' '<<finestLevel()<<' '<<columns<<' '<<attempts<<' '<<replays<<' '
     <<revision<<' '<<retention.size()<<'\n';
  if(input.amr.period_s>0.) hdr<<tags.periods<<' '<<tags.elapsed<<'\n';
  if(input.amr.pdf.coast) {
    for(int word:input.amr.pdf.stream) hdr<<word<<' ';
    hdr<<'\n';
  }
  for(unsigned remaining:retention) hdr<<remaining<<' ';
  hdr<<'\n';
  for(int lev=0;lev<=finestLevel();++lev) {
    const auto& ba=boxArray(lev);
    const auto& dm=DistributionMap(lev);
    const auto ratio=lev?refRatio(lev-1):ax::IntVect(1);
    ax::MultiFab valid(ba,dm,columns,0);
    ax::MultiFab::Copy(valid,levels[lev].state,0,0,columns,0);
#ifdef AMREX_USE_GPU
    device_to_host+=std::uint64_t(ba.numPts())*width*sizeof(double);
#endif
    hdr<<ratio<<' '<<checksum(valid,run.comm)<<'\n';
    ba.writeOn(hdr);
    hdr<<'\n';
    for(int p:dm.ProcessorMap()) hdr<<p<<' ';
    hdr<<'\n';
    ax::VisMF::Write(valid,(tmp/("State_"+std::to_string(lev))).generic_string());
  }
#ifndef AMREX_USE_GPU
  // Optional trailing metadata. Only a non-mesh mapping needs storage.
  // It preserves the reduction order of the next chemistry production.
  if(distributed) {
    hdr<<"CV_OWNERS1";
    for(int p:distributed->DistributionMap().ProcessorMap()) hdr<<' '<<p;
    hdr<<'\n';
  }
#endif
  status=output_collective_stage(run.comm,[&]()->Status{
#ifndef AMREX_USE_GPU
    if(input.amr.spray.vapor>=0 &&
       !output_write_file(tmp/("liquid_"+std::to_string(run.rank)),
                          spray_archive(report.accepted_steps,report.final_time),false,failure))
      return file_error;
#endif
    return output_write_file(tmp/ledger_name(run.rank),pack(run.ledger),false,failure)?
           Status{}:file_error;
  },failure);
  if(!status) return status;
  return output_collective_stage(run.comm,[&]()->Status{
    if(run.rank) return {};
    if(!output_write_file(tmp/"manifest",hdr.str(),false,failure) ||
       !output_sync_directory(tmp,failure)) return file_error;
    fs::rename(tmp,path);
    return output_sync_directory(parent,failure)?Status{}:file_error;
  },failure);
}

Status GasHierarchy::restore(const fs::path& path,ApplicationRunReport& report) {
  int ranks{},top{},fields{};
  std::array<ax::BoxArray,2> layout;
  std::array<ax::Vector<int>,2> owners;
  ax::Vector<int> chemistry_owners;
  std::uint64_t expected[2]{};
  auto& log=run.ledger;
  auto status=output_collective_stage(run.comm,[&]()->Status {
    // BoxArray::readFrom seeks back after probing the dimensionality.
    // Keep offsets byte-exact, including when the producer used LF on Windows.
    std::ifstream in(path/"manifest",std::ios::binary);
    std::string line;
    std::size_t count{};
    if(!std::getline(in,line)) return bad_archive;
    const bool untagged=input.grid.reaction && line==signature(input,true);
    if(!untagged && line!=signature(input)) return bad_archive;
    if(input.grid.reaction) {
      std::string saved;
      if(!untagged && !std::getline(in,saved)) return bad_archive;
      if(!reaction_io::restore(input.reaction,saved,untagged)) return bad_archive;
    }
    if(!(in>>report.accepted_steps>>report.final_time>>ranks>>top>>fields>>attempts>>replays
           >>revision>>count) || !report.accepted_steps || !(report.final_time>0.) ||
       !std::isfinite(report.final_time) || ranks<1 || top<0 || top>maxLevel() ||
       fields!=columns || count>std::size_t(Geom(0).Domain().numPts())) return bad_archive;
    if(input.amr.period_s>0. &&
       (!(in>>tags.periods>>tags.elapsed) || tags.periods>report.accepted_steps ||
        tags.elapsed>=input.amr.interval || tags.elapsed>report.accepted_steps-tags.periods ||
        !tags.valid(input.amr.period_s,report.final_time))) return bad_archive;
    if(input.amr.pdf.coast)
      for(int& word:input.amr.pdf.stream) if(!(in>>word)) return bad_archive;
    retention.resize(count);
    for(auto& remaining:retention) if(!(in>>remaining)) return bad_archive;
    for(int lev=0;lev<=top;++lev) {
      ax::IntVect ratio;
      auto& ba=layout[lev];
      if(!(in>>ratio>>expected[lev]) || ratio!=(lev?refRatio(lev-1):ax::IntVect(1)))
        return bad_archive;
      ba.readFrom(in);
      if(!in || ba.empty() || !ba.isDisjoint() || !Geom(lev).Domain().contains(ba.minimalBox()) ||
         (!lev && ba.numPts()!=Geom(lev).Domain().numPts()) || (lev && !ba.coarsenable(ratio)))
        return bad_archive;
      owners[lev].resize(ba.size());
      for(auto& p:owners[lev]) if(!(in>>p) || p<0 || p>=ranks) return bad_archive;
      if(!fs::is_regular_file(path/("State_"+std::to_string(lev)+"_H"))) return bad_archive;
    }
    in>>std::ws;
    if(!in.eof()) {
      if(!input.grid.reaction || !(in>>line) || line!="CV_OWNERS1") return bad_archive;
      chemistry_owners.resize(layout[top].size());
      for(int& p:chemistry_owners)
        if(!(in>>p) || p<0 || p>=ranks) return bad_archive;
      in>>std::ws;
      if(!in.eof()) return bad_archive;
    }
    if(!input.amr.subcells.mixed.empty()) {
      ax::BoxArray required;
      if(!top || !geometry_layout(required,false) || !layout[1].contains(required,true))
        return bad_archive;
    }
    log.initial.resize(width);
    log.boundary.resize(width);
    if(input.grid.reaction) log.production.resize(width-5);
    log.roundoff.resize(width+1+log.production.size());
    // Timers are per invocation. All ranks retain the physical step and
    // retry count. Distributed sums and their compensations are merged.
    GasLedger a=log;
    if(!read_account(path,0,a)) return bad_archive;
    log.last_dt=a.last_dt;
    log.retries=a.retries;
    for(int rank=run.rank;rank<ranks;rank+=run.size) {
      if(!read_account(path,rank,a) || a.last_dt!=log.last_dt || a.retries!=log.retries)
        return bad_archive;
      if(rank==run.rank) log=a;
      else {
        for(int k=0;k<width;++k) log.initial[k]+=a.initial[k];
        log.add(a.boundary,a.wall,a.production,a.roundoff.data());
        log.cuts+=a.cuts;
        log.failed+=a.failed;
        log.shared+=a.shared;
        log.reduced+=a.reduced;
        log.contacts+=a.contacts;
      }
    }
    return {};
  },&report.io_failure);
  if(!status) return status;
  if(input.grid.reaction && run.size>1) {
    // The input fingerprints already agree. An omitted range can still
    // resolve to either the archived closed interval or the current one.
    int legacy=input.reaction.range().upper_inclusive;
    if(MPI_Allreduce(MPI_IN_PLACE,&legacy,1,MPI_INT,MPI_SUM,run.comm)!=MPI_SUCCESS ||
       (legacy && legacy!=run.size)) return bad_archive;
  }
  SetFinestLevel(top);
  for(int lev=0;lev<=top;++lev) {
    const auto& ba=layout[lev];
    ax::DistributionMapping dm=ranks==run.size?ax::DistributionMapping(owners[lev]):
                                               ax::DistributionMapping(ba);
    SetBoxArray(lev,ba);
    SetDistributionMap(lev,dm);
    allocate(levels[lev],lev,ba,dm);
    ax::MultiFab valid(ba,dm,columns,0);
    ax::VisMF::Read(valid,(path/("State_"+std::to_string(lev))).generic_string());
#ifdef AMREX_USE_GPU
    device_to_host+=std::uint64_t(ba.numPts())*width*sizeof(double);
#endif
    if(checksum(valid,run.comm)!=expected[lev]) return bad_archive;
    ax::MultiFab::Copy(levels[lev].state,valid,0,0,columns,0);
  }
  if(top) interfaces();
#ifndef AMREX_USE_GPU
  if(ranks==run.size && !chemistry_owners.empty()) map_reactors(chemistry_owners);
  if(input.amr.pdf.fields && !pdf_valid()) return bad_archive;
  if(input.amr.spray.vapor>=0 && !spray_read(path,ranks,report.accepted_steps,report.final_time))
    return bad_archive;
#endif
  if(!std::isfinite(ceiling(0,report.final_time))) return bad_archive;
  if(!run.rank) std::printf("GAS mesh=amrex restart=%llu levels=%d ranks=%d->%d\n",
    static_cast<unsigned long long>(report.accepted_steps),top+1,ranks,run.size);
  return {};
}
}  // namespace hundun::detail
