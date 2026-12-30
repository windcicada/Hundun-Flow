// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#ifndef HUNDUN_AMREX_RUNNER
#include "supersonic_blocks_detail.hpp"
#include "mesh_locate_detail.hpp"
#ifdef HUNDUN_AMREX
#include "mesh_amrex_detail.hpp"
#endif
#endif
#include "data_sample_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_output_detail.hpp"
#include "io_visit_detail.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace hundun::detail {
namespace fs=std::filesystem;
namespace {
constexpr Status invalid{StatusCode::invalid_case,10640U};
constexpr Status bad_file{StatusCode::io_failure,10641U};
constexpr Status missing{StatusCode::numerical_failure,10642U};
constexpr Status comm_error{StatusCode::mpi_failure,10643U};
constexpr int metadata=9; // count, rank, level, ijk, xyz
constexpr auto border=UINT64_C(1)<<32;
}

struct GasProbes {
  struct Location {
    Int3 ijk{};
    Real3 centre{};
    std::size_t cell{};
    std::uint64_t key{UINT64_MAX};
    int level{},box{};
  };
  // Keep a common origin across ranks, grid changes and restarts. This
  // preserves small fluctuations even when the stored energy is large.
  struct Moment { double mean{},m2{},favre{},mass_m2{},origin{}; };
  std::vector<Location> slots;
  std::uint64_t revision{};
  std::vector<double> species;
  std::vector<double> local,global;
  std::vector<Moment> moments;
  std::vector<double> mass_time;
  std::uint64_t count{};
  double elapsed{};
  std::size_t width{};
  bool emitted{};
  std::size_t stride() const {return metadata+width;}
};

namespace {
#ifndef HUNDUN_AMREX_RUNNER
Status find_blocks(const GasRun& a,GasProbes& s,std::vector<int>& interior) {
  const auto& block=*a.blocks;
  const auto& g=block.mesh.grid;
  for(std::size_t j=0;j<block.wet.size();++j) {
    const int p=block.wet[j];
    const metric::CellBounds bounds(g,p);
    for(std::size_t i=0;i<s.slots.size();++i) {
      const auto x=a.input.sampling.points[i];
      if(!bounds.contains(x)) continue;
      const auto hit=metric::locate_point(g,p,x);
      if(hit.kind==metric::PointClass::invalid) return invalid;
      if(hit.kind==metric::PointClass::outside) continue;
      const bool inside=hit.kind==metric::PointClass::inside;
      interior[i]+=inside;
      const auto key=std::uint64_t(a.rank)+(inside?0:border);
      if(s.slots[i].key<=key) continue;
      const auto index=[&](int d){return (p/g.stride[d])%(g.n[d]+2)-1;};
      s.slots[i]={{index(0),index(1),index(2)},g.centre[p],j,key};
    }
  }
  return {};
}

Status find_cartesian(const GasRun& a,GasProbes& s,std::vector<int>& interior) {
  const auto& g=a.geometry;
  const auto b=a.patch.begin,n=a.patch.cells;
  for(std::size_t i=0;i<s.slots.size();++i) {
    const auto x=a.input.sampling.points[i];
    const auto index=[](const auto& axis,double t) {
      const auto f=axis.faces();
      if(t<f.data[0] || t>f.data[f.size-1]) return -1;
      return int(std::upper_bound(f.data+1,f.data+f.size-1,t)-(f.data+1));
    };
    const Int3 r{index(g.x(),x.x),index(g.y(),x.y),index(g.z(),x.z)};
    if(r.x<b.x || r.x>=b.x+n.x || r.y<b.y || r.y>=b.y+n.y || r.z<b.z || r.z>=b.z+n.z)
      continue;
    const auto j=std::size_t(r.x-b.x)+std::size_t(n.x)*(std::size_t(r.y-b.y)+
                 std::size_t(n.y)*std::size_t(r.z-b.z));
    if(a.input.grid.solid(j)) continue;
    interior[i]=1;
    const Real3 centre{g.x().centres().data[r.x],g.y().centres().data[r.y],g.z().centres().data[r.z]};
    s.slots[i]={r,centre,j,std::uint64_t(a.rank)};
  }
  return {};
}
#endif

// Store the unnormalised sums exactly at the same accepted step as U.
std::string encode(const GasRun& a,const ApplicationRunReport& report) {
  const auto& s=*a.probes;
  std::ostringstream out;
  out<<std::setprecision(17)<<"gas_probes 2 "<<a.input.identity<<' '<<report.accepted_steps
     <<' '<<report.final_time<<' '<<s.mass_time.size()<<' '<<s.width<<' '<<s.count<<' '<<s.elapsed<<'\n';
  for(double x:s.mass_time) out<<x<<'\n';
  for(const auto& m:s.moments) out<<m.mean<<' '<<m.m2<<' '<<m.favre<<' '<<m.mass_m2<<' '<<m.origin<<'\n';
  return out.str();
}
PlanFingerprint digest(const std::string& data) {
  case_input::Hash64 h;
  h.text(data);
  return h.finish();
}
Status restore(GasRun& a,const fs::path& dir,const ApplicationRunReport& report) {
  auto& s=*a.probes;
  const auto path=dir/"probes.dat";
  if(fs::file_size(path)>512+32*s.mass_time.size()+160*s.moments.size()) return bad_file;
  std::ifstream src(path,std::ios::binary);
  PlanFingerprint checksum{},identity{};
  if(!(src>>checksum) || src.get()!='\n') return bad_file;
  const std::string data{std::istreambuf_iterator<char>(src),{}};
  if(digest(data)!=checksum) return bad_file;
  std::istringstream in(data);
  std::string tag;
  std::uint64_t version{},step{},points{},width{};
  double time{};
  const auto first=a.input.sampling.first;
  if(!(in>>tag>>version>>identity>>step>>time>>points>>width>>s.count>>s.elapsed) ||
     tag!="gas_probes" || (version!=1 && version!=2) || identity!=a.input.identity || step!=report.accepted_steps ||
     time!=report.final_time || points!=s.mass_time.size() || width!=s.width ||
     s.count!=(step>=first?step-first+1:0) || !std::isfinite(s.elapsed) ||
     (s.count?!(s.elapsed>0.):s.elapsed!=0.)) return bad_file;
  for(double& x:s.mass_time)
    if(!(in>>x) || !std::isfinite(x) || (s.count?!(x>0.):x!=0.)) return bad_file;
  for(auto& m:s.moments) {
    if(!(in>>m.mean>>m.m2>>m.favre>>m.mass_m2) ||
       !std::isfinite(m.mean) || !std::isfinite(m.m2) ||
       !std::isfinite(m.favre) || !std::isfinite(m.mass_m2)) return bad_file;
    if(version==2) {
      if(!(in>>m.origin) || !std::isfinite(m.origin)) return bad_file;
    } else {
      // First format persisted absolute means. Its M2 is already central.
      m.origin=m.mean;
      m.mean=0.;
      m.favre-=m.origin;
    }
  }
  in>>std::ws;
  return in.eof()?Status{}:bad_file;
}

void headings(std::ostream& out,const GasCase& c,const std::string& prefix) {
  const auto column=[&](const std::string& name) {
    out<<",\"";
    for(char x:prefix+name) {
      if(x=='"') out<<'"';
      out<<x;
    }
    out<<'"';
  };
  for(const auto& n:{"rho_kg_m3","u_m_s","v_m_s","w_m_s","p_pa","T_K","rhoE_J_m3"}) column(n);
  for(const auto& n:c.names) column(gas_species_field(n));
}

Status record(GasRun& a,const fs::path& root,ApplicationRunReport& report,bool final) {
  auto& s=*a.probes;
  const auto& plan=a.input.sampling;
  const auto step=report.accepted_steps;
  const double dt=a.step.dt;
  s.elapsed+=dt;
  ++s.count;
  const bool emit=final || step%plan.interval==0;
  std::ostringstream raw,stats;
  if(emit) {
    raw<<std::setprecision(17);
    stats<<std::setprecision(17);
    if(!s.emitted) {
      raw<<"step,time_s,id,x_m,y_m,z_m,rank,level,i,j,k,cx_m,cy_m,cz_m,dt_s";
      headings(raw,a.input,"");
      raw<<'\n';
      stats<<"step,time_s,id,count,elapsed_s,rho_time_kg_s_m3";
      for(auto prefix:{"mean_","variance_","favre_","favre_variance_"}) headings(stats,a.input,prefix);
      stats<<'\n';
    }
  }
  for(std::size_t i=0;i<plan.points.size();++i) {
    const double* row=s.global.data()+i*s.stride();
    const double* fields=row+metadata;
    if(row[0]!=1. || !(fields[0]>0.)) return missing;
    const auto weight=fields[0]*dt;
    auto& mass=s.mass_time[i];
    mass+=weight;
    auto* m=s.moments.data()+i*s.width;
    for(std::size_t j=0;j<s.width;++j) {
      auto& r=m[j];
      if(s.count==1) r.origin=fields[j];
      const auto dx=fields[j]-r.origin;
      SampleRow::update(dx,dt,s.elapsed,r.mean,r.m2);
      SampleRow::update(dx,weight,mass,r.favre,r.mass_m2);
      if(!std::isfinite(r.m2) || !std::isfinite(r.mass_m2)) return missing;
    }
    if(!emit) continue;
    const auto x=plan.points[i];
    raw<<step<<','<<report.final_time<<','<<i<<','<<x.x<<','<<x.y<<','<<x.z;
    for(int j=1;j<metadata;++j) raw<<','<<row[j];
    raw<<','<<dt;
    for(std::size_t j=0;j<s.width;++j) raw<<','<<fields[j];
    raw<<'\n';
    stats<<step<<','<<report.final_time<<','<<i<<','<<s.count<<','<<s.elapsed<<','<<mass;
    for(std::size_t j=0;j<s.width;++j) stats<<','<<(m[j].origin+m[j].mean);
    for(std::size_t j=0;j<s.width;++j) stats<<','<<m[j].m2/s.elapsed;
    for(std::size_t j=0;j<s.width;++j) stats<<','<<(m[j].origin+m[j].favre);
    for(std::size_t j=0;j<s.width;++j) stats<<','<<m[j].mass_m2/mass;
    stats<<'\n';
  }
  if(emit) {
    if(!output_write_file(root/"probes.csv",raw.str(),s.emitted,&report.io_failure) ||
       !output_write_file(root/"probe_stats.csv",stats.str(),s.emitted,&report.io_failure)) return bad_file;
    s.emitted=true;
  }
  return {};
}

void read_cell(const GasCase& c,double* row,int rank,int level,Int3 ijk,Real3 centre,
               const GasConserved& resolved,double energy) {
  row[0]+=1.;
  row[1]=rank; row[2]=level;
  row[3]=ijk.x; row[4]=ijk.y; row[5]=ijk.z;
  row[6]=centre.x; row[7]=centre.y; row[8]=centre.z;
  auto* v=row+metadata;
  const auto n=c.names.size()-1;
  GasRecovery q;
  q.primitive.fractions={n?v+7:nullptr,n};
  if(!c.gas.recover(resolved,q)) {
    row[0]=-1.;
    return;
  }
  v[0]=resolved.density;
  v[1]=q.primitive.velocity.x; v[2]=q.primitive.velocity.y; v[3]=q.primitive.velocity.z;
  v[4]=q.primitive.pressure_pa; v[5]=q.primitive.temperature_k;
  v[6]=energy;
  double sum{};
  for(std::size_t k=0;k<n;++k) sum+=v[7+k];
  v[7+n]=1.-sum;
}
}  // namespace

#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
Status GasHierarchy::probe_layout(GasProbes& s) const {
  s.species.resize(input.names.size()-1);
  for(std::size_t i=0;i<s.slots.size();++i) {
    const auto x=input.sampling.points[i];
    const auto pos=locate({x.x,x.y,x.z},true);
    if(pos.owner<0 || solid(pos.level,pos.cell)) {
      if(!run.rank) std::fprintf(stderr,"probe %zu has no active gas cell\n",i);
      return invalid;
    }
    const auto box=boxArray(pos.level)[pos.box];
    const auto ijk=tuple(pos.cell);
    const auto centre=block_view(box,box,Geom(pos.level)).centre(ijk);
    s.slots[i]={ijk,centre,0,std::uint64_t(pos.owner),pos.level,pos.box};
  }
  s.revision=revision;
  return {};
}

Status GasHierarchy::read_probes(GasProbes& s) const {
  if(s.revision!=revision) {
    const auto rebound=output_collective_stage(run.comm,[&](){return probe_layout(s);});
    if(!rebound) return rebound;
  }
  for(std::size_t i=0;i<s.slots.size();++i) {
    const auto& pos=s.slots[i];
    if(pos.key!=std::uint64_t(run.rank)) continue;
    const auto idx=pos.ijk;
    const ax::IntVect iv(idx.x,idx.y,idx.z);
    if(pos.level<finestLevel() && !leaf.const_array(pos.box)(iv)) continue;
    const auto a=levels[pos.level].state.const_array(pos.box);
    const auto state=cell(a,iv,{s.species.data(),s.species.size()},input.amr.thermal_moment);
    read_cell(input,s.local.data()+i*s.stride(),run.rank,pos.level,idx,pos.centre,state,a(iv,4));
  }
  return {};
}
#endif

Status bind_probes(GasRun& a,const ApplicationRunOptions& options,ApplicationRunReport& report) {
  const auto n=a.input.sampling.points.size();
  std::vector<int> interior;
  std::vector<std::uint64_t> owners;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    a.probes=std::make_shared<GasProbes>();
    auto& s=*a.probes;
    s.width=7+a.input.names.size();
    if(!n || n>std::size_t(INT_MAX)/s.stride()) return invalid;
    s.local.resize(n*s.stride());
    if(!a.rank) {
      s.global.resize(s.local.size());
      s.mass_time.resize(n);
      s.moments.resize(n*s.width);
      if(!options.restart_directory.empty()) {
        auto loaded=restore(a,options.restart_directory,report);
        if(!loaded) return loaded;
      }
    }
#ifndef HUNDUN_AMREX_RUNNER
    s.slots.resize(n);
#ifdef HUNDUN_AMREX
    if(a.hierarchy) return a.hierarchy->probe_layout(s);
#endif
    interior.resize(n);
    owners.resize(n);
    return a.blocks?find_blocks(a,s,interior):find_cartesian(a,s,interior);
#else
    return invalid;
#endif
  },&report.io_failure);
  if(!status || a.hierarchy) return status;
  auto& slots=a.probes->slots;
  for(std::size_t i=0;i<n;++i) owners[i]=slots[i].key;
  if(MPI_Allreduce(MPI_IN_PLACE,owners.data(),int(n),MPI_UINT64_T,MPI_MIN,a.comm)!=MPI_SUCCESS ||
     MPI_Allreduce(MPI_IN_PLACE,interior.data(),int(n),MPI_INT,MPI_SUM,a.comm)!=MPI_SUCCESS) return comm_error;
  for(std::size_t i=0;i<n;++i) {
    if(interior[i]>1 || owners[i]==UINT64_MAX) {
      if(!a.rank) std::fprintf(stderr,"probe %zu has ambiguous or missing gas cell\n",i);
      return invalid;
    }
    if(slots[i].key!=owners[i]) slots[i].key=UINT64_MAX;
  }
  return {};
}

Status sample_gas(GasRun& a,const ApplicationRunOptions& options,ApplicationRunReport& report,bool final) {
  if(report.accepted_steps<a.input.sampling.first) return {};
  auto& s=*a.probes;
  std::fill(s.local.begin(),s.local.end(),0.);
#if defined(HUNDUN_AMREX) && !defined(HUNDUN_AMREX_RUNNER)
  if(a.hierarchy) {
    const auto status=a.hierarchy->read_probes(s);
    if(!status) return status;
  } else
#endif
  for(std::size_t i=0;i<s.slots.size();++i) {
    const auto& pos=s.slots[i];
    if(pos.key==UINT64_MAX) continue;
    read_cell(a.input,s.local.data()+i*s.stride(),a.rank,0,pos.ijk,pos.centre,
              a.resolved(pos.cell),a.states[pos.cell].energy_density);
  }
  if(MPI_Reduce(s.local.data(),s.global.data(),int(s.local.size()),MPI_DOUBLE,MPI_SUM,0,a.comm)!=MPI_SUCCESS)
    return comm_error;
  return output_collective_stage(a.comm,[&]() -> Status {
    return a.rank?Status{}:record(a,options.run_directory,report,final);
  },&report.io_failure);
}

Status save_probes(const GasRun& a,const fs::path& dir,ApplicationRunReport& report) {
  const auto data=encode(a,report);
  return output_write_file(dir/"probes.dat",std::to_string(digest(data))+'\n'+data,false,&report.io_failure)
       ?Status{}:bad_file;
}
}  // namespace hundun::detail
