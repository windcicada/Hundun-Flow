// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_output_detail.hpp"
#include "io_reaction_range_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <utility>

namespace hundun::detail {
namespace {
namespace fs=std::filesystem;
constexpr Status kRead{StatusCode::invalid_case,865U};
constexpr Status kFile{StatusCode::io_failure,866U};
constexpr Status kMpi{StatusCode::mpi_failure,867U};
// Both omitted wall laws and omitted chemistry bounds have historical
// semantics. Check the format word in the manifest and every shard.
constexpr std::uint64_t range_flag=64U;
std::uint64_t format(const GasRun& a,bool untagged=false) noexcept {
  const auto& c=a.input;
  const bool thermal=c.implicit_wall && c.control.wall_flux==GasWallFlux::thermal;
  return (c.grid.reaction?2U:1U)+(thermal?2U:0U)+(a.drops?4U:0U)+(a.blocks?8U:0U)+(c.thermal_moment?16U:0U)+
      (c.block_pdf.fields?32U:0U)+(c.grid.reaction && !untagged?range_flag:0U);
}
using Bytes=std::vector<std::uint8_t>;
using Hash=case_input::Hash64;

std::string filename(int rank) { return "rank"+std::to_string(rank)+".bin"; }

// Explicit little-endian 64-bit words. Never persist views, object padding,
// stages or halo data. Identical packing order on read and write.
struct Stream {
  Bytes& bytes;
  bool reading;
  std::size_t position{};
  bool valid{true};
  void word(std::uint64_t& u) {
    if(reading) {
      if(position+8>bytes.size()) { valid=false; return; }
      u=0;
      for(unsigned k=0;k<8;++k) u|=std::uint64_t(bytes[position++])<<(8*k);
    } else for(unsigned k=0;k<8;++k) bytes.push_back(std::uint8_t(u>>(8*k)));
  }
  void expect(std::uint64_t expected) {
    auto stored=expected;
    word(stored);
    if(stored!=expected) valid=false;
  }
  void scalar(double& x) {
    std::uint64_t u{};
    static_assert(sizeof(x)==sizeof(u));
    if(!reading) std::memcpy(&u,&x,sizeof(u));
    word(u);
    if(reading) std::memcpy(&x,&u,sizeof(u));
    if(!std::isfinite(x)) valid=false;
  }
  void triple(Int3& n) {
    for(auto* p:{&n.x,&n.y,&n.z}) {
      std::uint64_t v=*p;
      word(v);
      if(v>std::uint64_t(std::numeric_limits<std::int32_t>::max())) valid=false;
      else *p=std::int32_t(v);
    }
  }
};

std::size_t bytes_needed(const GasRun& a,std::size_t count) noexcept {
  const auto width=a.stored_width(),fixed=30+2*a.ledger.boundary.size()+a.ledger.production.size();
  if(count>(std::numeric_limits<std::size_t>::max()/8-fixed)/width) return 0;
  return 8*(fixed+count*width);
}

bool same(Int3 x,Int3 y) noexcept { return x.x==y.x && x.y==y.y && x.z==y.z; }

std::size_t block_cells(Int3 size) noexcept {
  if(size.x<=0 || size.y<=0 || size.z<=0) return 0;
  const auto plane=std::uint64_t(size.x)*size.y;
  if(plane>std::numeric_limits<std::size_t>::max()/size.z) return 0;
  return std::size_t(plane)*size.z;
}

bool legal(const MeshPatch& p,Int3 global,int rank,int ranks) noexcept {
  const auto b=p.begin,n=p.cells,g=p.process_grid,c=p.process_coord;
  if(block_cells(g)!=std::size_t(ranks)) return false;
  auto fits=[](int start,int count,int length,int parts,int at) {
    return start>=0 && count>0 && count<=length-start && at>=0 && at<parts && parts<=length;
  };
  return fits(b.x,n.x,global.x,g.x,c.x) && fits(b.y,n.y,global.y,g.y,c.y) &&
         fits(b.z,n.z,global.z,g.z,c.z) && rank==c.x+g.x*(c.y+g.y*c.z);
}

void state_data(Stream& s,GasRun& a) {
  for(std::size_t i=0;i<a.states.size();++i) {
    auto& cell=a.states[i];
    s.scalar(cell.density);
    s.scalar(cell.momentum_density.x);
    s.scalar(cell.momentum_density.y);
    s.scalar(cell.momentum_density.z);
    s.scalar(cell.energy_density);
    for(std::size_t k=0;k<cell.species_density.size;++k) s.scalar(cell.species_density.data[k]);
    if(a.input.thermal_moment) s.scalar(a.moments[i]);
    if(a.input.block_pdf.fields) {
      const auto stride=std::size_t(a.input.block_pdf.extra(int(5+cell.species_density.size)));
      for(std::size_t k=0;k<stride;++k) s.scalar(a.samples[i*stride+k]);
    }
  }
}

// The on-disk order is unchanged. Delay decoding cells until each record
// is on the current owner. Headers and cumulative integrals stay local.
bool transfer(Stream& s,GasRun& a,MeshPatch& patch,GasLedger& ledger,int rank,int ranks,
              std::uint64_t step,double time,std::size_t& offset,bool untagged=false) {
  s.expect(0x53414746484e4448ULL);
  s.expect(format(a,untagged));
  s.expect(a.input.identity);
  s.expect(a.input.gas.thermo().fingerprint());
  s.expect(rank);
  s.expect(ranks);
  s.triple(patch.begin);
  s.triple(patch.cells);
  if(a.blocks) {
    // Native blocks retain the rank file and compact wet traversal.
    // A rectangular remap would discard both geometry and holes.
    s.expect(a.wet_identity);
    for(int i=0;i<5;++i) s.expect(0);
    if(!s.valid || !same(patch.begin,a.patch.begin) || !same(patch.cells,a.patch.cells))
      return false;
  } else {
    s.triple(patch.process_grid);
    s.triple(patch.process_coord);
    if(!s.valid || !legal(patch,a.geometry.global_cells(),rank,ranks)) return false;
  }
  const auto count=a.blocks?a.states.size():block_cells(patch.cells);
  const auto length=bytes_needed(a,count);
  if((!count && !a.blocks) || !length || (s.reading?s.bytes.size()!=length:count!=a.states.size())) return false;
  s.expect(step);
  auto saved=time;
  s.scalar(saved);
  if(saved!=time) return false;
  s.expect(ledger.boundary.size());
  s.scalar(ledger.last_dt);
  s.scalar(ledger.wall);
  s.word(ledger.retries);
  s.word(ledger.cuts);
  s.word(ledger.failed);
  s.word(ledger.shared);
  s.word(ledger.reduced);
  s.word(ledger.contacts);
  s.expect(count);
  for(auto& v:ledger.initial) s.scalar(v);
  for(auto& v:ledger.boundary) s.scalar(v);
  if(s.reading) {
    offset=s.position;
    s.position+=count*8*a.stored_width();
  } else state_data(s,a);
  for(auto& v:ledger.production) s.scalar(v);
  return s.valid && ledger.last_dt>0. && s.bytes.size()==length &&
         (!s.reading || s.position==length);
}

std::string metadata(const GasRun& a,std::uint64_t step,double time,int ranks,bool untagged=false) {
  std::ostringstream out;
  out<<(a.blocks?"HUNDUN_BLOCK_TOTAL_ENERGY ":"HUNDUN_EULER_TOTAL_ENERGY ")<<format(a,untagged)<<"\n"
     <<step<<" "<<std::setprecision(17)<<time<<" "<<ranks<<"\n"
     <<"SI "<<a.input.identity<<" "<<a.input.gas.thermo().fingerprint();
  if(a.blocks) out<<" fixed_decomp\nwet_i_fast ";
  else {
    const auto n=a.geometry.global_cells();
    out<<" "<<a.geometry.fingerprint()<<"\n"<<n.x<<" "<<n.y<<" "<<n.z<<" ";
  }
  out<<int(a.input.control.scheme)<<" "<<a.input.control.cfl<<"\n"
     <<"rho rhoU rhoV rhoW rhoE";
  for(std::size_t k=0;k+1<a.input.names.size();++k) out<<" rhoY_"<<a.input.names[k];
  if(a.input.thermal_moment) out<<" unresolved_internal_energy_J_m3";
  const auto& pdf=a.input.block_pdf;
  for(int j=0;j<pdf.fields;++j) {
    for(std::size_t k=0;k+1<a.input.names.size();++k)
      out<<" d_rhoY_"<<a.input.names[k]<<"_"<<j;
    out<<" d_rhoE_"<<j;
  }
  if(pdf.root) out<<" rho_valid rho_branch rho_root rho_kappa";
  out<<"\nclosure "<<a.input.names.back()<<"\n";
  if(a.drops) {
    out<<"fixed_spray 1 "<<gas_drops_snapshot(a).identity<<" "<<a.input.vapor_slot;
    if(a.input.drops->reversible) out<<" reversible";
    out<<'\n';
  }
  return out.str();
}

// Fixed liquid state travels with its owning gas shard and checksum. The
// ordinary gas prefix is unchanged, and old gas-only files have no suffix.
bool append_drops(Bytes& bytes,GasRun& a) {
  const auto view=gas_drops_snapshot(a);
  if(view.variable_cell_bytes.size!=a.states.size() ||
     view.values.size>gas_drops_capacity(a)) return false;
  Stream s{bytes,false};
  s.expect(view.identity);
  s.expect(view.values.size);
  for(auto& v:a.ledger.phase) s.scalar(v);
  for(std::size_t i=0;i<view.variable_cell_bytes.size;++i)
    s.expect(view.variable_cell_bytes.data[i]);
  if(view.values.size)
    bytes.insert(bytes.end(),view.values.data,view.values.data+view.values.size);
  return s.valid;
}

std::size_t drops_header(const GasRun& a) {
  return bytes_needed(a,a.states.size())+8*(2+a.ledger.phase.size()+a.states.size());
}

struct DropRecords {
  PlanFingerprint cell_record_identity{};
  Bytes cell_records;
  std::vector<std::uint32_t> cell_record_lengths;
  RestartCellRecordsView view() const {
    return {cell_record_identity,0,{cell_records.data(),cell_records.size()},
            {cell_record_lengths.data(),cell_record_lengths.size()}};
  }
};

bool decode_drops(Bytes& bytes,GasRun& a,GasLedger& ledger,DropRecords& image) {
  const auto base=bytes_needed(a,a.states.size());
  Stream s{bytes,true,base};
  image.cell_record_identity=gas_drops_snapshot(a).identity;
  s.expect(image.cell_record_identity);
  s.expect(bytes.size()-drops_header(a));
  ledger.phase.resize(a.ledger.phase.size());
  for(auto& v:ledger.phase) s.scalar(v);
  image.cell_record_lengths.resize(a.states.size());
  std::size_t remaining=bytes.size()-drops_header(a);
  for(auto& length:image.cell_record_lengths) {
    std::uint64_t value{};
    s.word(value);
    if(value>remaining || value>UINT32_MAX) return false;
    remaining-=value;
    length=std::uint32_t(value);
  }
  if(!s.valid || remaining || s.position!=drops_header(a)) return false;
  image.cell_records.assign(bytes.begin()+s.position,bytes.end());
  bytes.resize(base);
  return true;
}

std::uint64_t checksum(const Bytes& bytes) noexcept {
  Hash h;
  h.bytes(bytes.data(),bytes.size());
  return h.finish();
}

// One optional companion for the whole checkpoint keeps both native rank
// formats intact. Each record is bound to its rank file and self-checked.
std::size_t record_size(const GasRun& a) noexcept {
  return 8*(a.ledger.roundoff.size()+2);
}

bool carries(Stream& stream,GasLedger& ledger,std::uint64_t sum) {
  stream.expect(sum);
  for(auto& value:ledger.roundoff) stream.scalar(value);
  if(!stream.valid) return false;
  Hash hash;
  hash.bytes(stream.bytes.data(),stream.reading?stream.position:stream.bytes.size());
  stream.expect(hash.finish());
  return stream.valid;
}

struct Restart {
  std::uint64_t step{},identity{};
  double time{};
  int ranks{};
  bool has_roundoff{},untagged{};
  std::vector<std::uint64_t> sums;
};

Status manifest(GasRun& a,const fs::path& dir,Restart& source) {
  const auto file=dir/"manifest";
  if(!fs::is_regular_file(file)) return kRead;
  std::ifstream info(file,std::ios::binary);
  std::string tag;
  std::uint64_t version{};
  if(!(info>>tag>>version>>source.step>>source.time>>source.ranks) || !source.step ||
     !(source.time>0.) || !std::isfinite(source.time) || source.ranks<1 ||
     (a.blocks?source.ranks!=a.size:
               std::size_t(source.ranks)>block_cells(a.geometry.global_cells()))) return kRead;
  const auto length=fs::file_size(file);
  if(length>65536U+24ULL*source.ranks || length<std::uint64_t(source.ranks)*2) return kRead;
  info.seekg(0);
  std::string header{std::istreambuf_iterator<char>(info),std::istreambuf_iterator<char>()};
  if(a.drops && a.size!=source.ranks) return kRead;
  source.untagged=a.input.grid.reaction && !(version&range_flag);
  if(!a.blocks && a.input.implicit_wall && (version&~range_flag)==(a.input.grid.reaction?2U:1U))
    a.input.control.wall_flux=GasWallFlux::mirror;
  const auto expected=metadata(a,source.step,source.time,source.ranks,source.untagged);
  if(header.compare(0,expected.size(),expected)!=0) return kRead;
  std::istringstream input(header);
  input.seekg(std::streamoff(expected.size()));
  if(a.input.grid.reaction) {
    std::string saved;
    if(!source.untagged && !std::getline(input,saved)) return kRead;
    if(!reaction_io::restore(a.input.reaction,saved,source.untagged)) return kRead;
  }
  source.sums.resize(source.ranks);
  for(auto& sum:source.sums) if(!(input>>sum)) return kRead;
  if(input>>tag) return kRead;
  const auto extra=dir/"roundoff";
  source.has_roundoff=fs::exists(extra);
  if(a.blocks && !source.has_roundoff) return kRead;
  if(source.has_roundoff && (!fs::is_regular_file(extra) ||
     fs::file_size(extra)!=record_size(a)*source.ranks)) return kRead;
  Hash hash;
  hash.text(header);
  hash.integer(int(source.has_roundoff));
  source.identity=hash.finish();
  return {};
}

// Counters for faces and local failures, and integrals including total
// chemical production, are summed across ranks only at reporting time.
// Keep each old contribution on exactly one reader, not every recipient.
void accumulate(GasLedger& dest,const GasLedger& src) {
  for(std::size_t k=0;k<src.initial.size();++k) dest.initial[k]+=src.initial[k];
  dest.add(src.boundary,src.wall,src.production,src.roundoff.data());
  dest.cuts+=src.cuts;
  dest.failed+=src.failed;
  dest.shared+=src.shared;
  dest.reduced+=src.reduced;
  dest.contacts+=src.contacts;
}

struct Shard {
  MeshPatch patch;
  GasLedger ledger;
  Bytes bytes;
  DropRecords droplets;
  std::size_t offset{};

  Status load(GasRun& a,const fs::path& dir,const Restart& source,int rank) {
    const auto file=dir/filename(rank);
    if(!fs::is_regular_file(file)) return kRead;
    const auto length=fs::file_size(file);
    const auto global=a.blocks?a.states.size():block_cells(a.geometry.global_cells());
    const auto minimum=a.drops?drops_header(a):bytes_needed(a,a.blocks?global:1);
    const auto maximum=a.drops?minimum+gas_drops_capacity(a):bytes_needed(a,global);
    if(length<minimum || length>maximum ||
       length>std::uintmax_t(std::numeric_limits<std::streamsize>::max())) return kRead;
    bytes.resize(std::size_t(length));
    std::ifstream data(file,std::ios::binary);
    if(!data.read(reinterpret_cast<char*>(bytes.data()),std::streamsize(length)) ||
       checksum(bytes)!=source.sums[rank]) return kRead;
    if(a.drops && !decode_drops(bytes,a,ledger,droplets)) return kRead;
    ledger.initial.resize(a.ledger.initial.size());
    ledger.boundary.resize(a.ledger.boundary.size());
    ledger.production.resize(a.ledger.production.size());
    ledger.roundoff.resize(a.ledger.roundoff.size());
    Stream in{bytes,true};
    if(!transfer(in,a,patch,ledger,rank,source.ranks,source.step,source.time,offset,source.untagged)) return kRead;
    if(source.has_roundoff) {
      Bytes record(record_size(a));
      std::ifstream file_in(dir/"roundoff",std::ios::binary);
      file_in.seekg(std::streamoff(rank*record.size()));
      if(!file_in.read(reinterpret_cast<char*>(record.data()),std::streamsize(record.size()))) return kRead;
      Stream extra{record,true};
      if(!carries(extra,ledger,source.sums[rank])) return kRead;
    }
    return {};
  }
};

bool direct(const MeshPatch& a,const MeshPatch& b) noexcept {
  return same(a.begin,b.begin) && same(a.cells,b.cells) &&
         same(a.process_grid,b.process_grid) && same(a.process_coord,b.process_coord);
}

Status restore_shards(GasRun& a,const fs::path& dir,const Restart& source,
                      IoFailureContext& failure) {
  GasRemap remap;
  std::uint64_t common[5]{};
  std::fill(a.ledger.initial.begin(),a.ledger.initial.end(),0.);
  // The writer stores each global retry count and last step length on all
  // old ranks. Check them, including when some new ranks have no input file.
  for(std::int64_t first=0;first<source.ranks;first+=a.size) {
    Shard part;
    const bool active=first+a.rank<source.ranks;
    auto status=output_collective_stage(a.comm,[&]() -> Status {
      return active?part.load(a,dir,source,int(first+a.rank)):Status{};
    },&failure);
    if(!status) return status;
    if(!first) {
      if(!a.rank) {
        common[0]=part.ledger.retries;
        std::memcpy(&common[1],&part.ledger.last_dt,8);
        common[2]=part.patch.process_grid.x;
        common[3]=part.patch.process_grid.y;
        common[4]=part.patch.process_grid.z;
      }
      if(MPI_Bcast(common,5,MPI_UINT64_T,0,a.comm)!=MPI_SUCCESS) return kMpi;
      a.ledger.retries=common[0];
      std::memcpy(&a.ledger.last_dt,&common[1],8);
    }
    status=output_collective_stage(a.comm,[&]() -> Status {
      if(!active) return {};
      const auto& g=part.patch.process_grid;
      if(part.ledger.retries!=a.ledger.retries || part.ledger.last_dt!=a.ledger.last_dt ||
         std::uint64_t(g.x)!=common[2] || std::uint64_t(g.y)!=common[3] ||
         std::uint64_t(g.z)!=common[4]) return kRead;
      if(!first) a.ledger=std::move(part.ledger);
      else accumulate(a.ledger,part.ledger);
      return {};
    },&failure);
    if(!status) return status;
    if(source.ranks==a.size) {
      int unchanged=direct(part.patch,a.patch);
      if(MPI_Allreduce(MPI_IN_PLACE,&unchanged,1,MPI_INT,MPI_MIN,a.comm)!=MPI_SUCCESS) return kMpi;
      if(unchanged) {
        status=output_collective_stage(a.comm,[&]() -> Status {
          Stream in{part.bytes,true,part.offset};
          state_data(in,a);
          return in.valid?Status{}:kRead;
        },&failure);
        if(status && a.drops) status=restore_gas_drops(a,source.step,part.droplets.view());
        return status;
      }
      if(a.drops || a.blocks) return kRead;
    }
    status=remap.exchange(a,part.patch,active?part.bytes.data()+part.offset:nullptr);
    if(!status) return status;
  }
  return output_collective_stage(a.comm,[&]() -> Status {
    if(remap.covered.size()!=a.states.size() ||
       std::find(remap.covered.begin(),remap.covered.end(),0)!=remap.covered.end()) return kRead;
    Stream in{remap.cells,true};
    state_data(in,a);
    return in.valid && in.position==remap.cells.size()?Status{}:kRead;
  },&failure);
}
}  // namespace

Status write_gas_restart(GasRun& a,const fs::path& root,ApplicationRunReport& report) {
  fs::path base,dir,tmp;
  const auto step=report.accepted_steps;
  Bytes records,local;
  const auto stride=record_size(a);
  if(stride>std::size_t(std::numeric_limits<int>::max())) return kFile;
  auto* failure=&report.io_failure;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    base=root/"Restart";
    dir=base/("s"+std::to_string(step));
    tmp=base/(".s"+std::to_string(step)+".partial");
    if(a.rank==0) {
      fs::create_directories(base);
      if(fs::exists(dir) || !fs::create_directory(tmp)) return kFile;
      records.resize(stride*a.size);
      if(a.probes) return save_probes(a,tmp,report);
    }
    return {};
  },failure);
  if(!status) return status;
  status=output_collective_stage(a.comm,[&]() -> Status {
    Bytes bytes;
    bytes.reserve(a.drops?drops_header(a)+gas_drops_snapshot(a).values.size:
                          bytes_needed(a,a.states.size()));
    Stream out{bytes,false};
    auto patch=a.patch;
    std::size_t offset{};
    if(!transfer(out,a,patch,a.ledger,a.rank,a.size,step,report.final_time,offset)) return kFile;
    if(a.drops && !append_drops(bytes,a)) return kFile;
    local.reserve(stride);
    Stream extra{local,false};
    if(!carries(extra,a.ledger,checksum(bytes)) || local.size()!=stride) return kFile;
    return output_write_file(tmp/filename(a.rank),bytes.data(),bytes.size(),
                             OutputFileMode::exclusive,failure)?Status{}:kFile;
  },failure);
  if(!status) return status;
  if(MPI_Gather(local.data(),int(stride),MPI_BYTE,records.data(),int(stride),MPI_BYTE,
                0,a.comm)!=MPI_SUCCESS) return kMpi;
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    auto header=metadata(a,step,report.final_time,a.size);
    if(a.input.grid.reaction) header+=reaction_io::record(a.input.reaction)+"\n";
    for(int rank=0;rank<a.size;++rank) {
      Stream record{records,true,stride*rank};
      std::uint64_t sum{};
      record.word(sum);
      header+=std::to_string(sum)+"\n";
    }
    if(!output_write_file(tmp/"roundoff",records.data(),records.size(),OutputFileMode::exclusive,failure) ||
       !output_write_file(tmp/"manifest",header,false,failure) ||
       !output_sync_directory(tmp,failure)) return kFile;
    fs::rename(tmp,dir);
    return output_sync_directory(base,failure)?Status{}:kFile;
  },failure);
}

Status read_gas_restart(GasRun& a,const fs::path& dir,ApplicationRunReport& report) {
  Restart source;
  auto status=output_collective_stage(a.comm,[&]() { return manifest(a,dir,source); },&report.io_failure);
  if(!status) return status;
  // Agree on the complete manifest before scheduling any shard exchange.
  auto minimum=source.identity,maximum=source.identity;
  if(MPI_Allreduce(MPI_IN_PLACE,&minimum,1,MPI_UINT64_T,MPI_MIN,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,&maximum,1,MPI_UINT64_T,MPI_MAX,a.comm)!=MPI_SUCCESS) return kMpi;
  if(minimum!=maximum) return kRead;
  status=restore_shards(a,dir,source,report.io_failure);
  if(!status) return status;
  report.accepted_steps=source.step;
  report.final_time=source.time;
  report.restart_source_plan=a.input.identity;
  report.restart_source_schema=format(a,source.untagged);
  return {};
}
}  // namespace hundun::detail
