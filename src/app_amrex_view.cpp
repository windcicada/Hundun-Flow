// SPDX-License-Identifier: Apache-2.0
// Offline fixed-grid visualization and point samples. No time advancement.
#include "mesh_amrex_pdf_detail.hpp"
#include "io_output_detail.hpp"
#include "io_reaction_range_detail.hpp"
#include "mesh_plane_detail.hpp"
#include "io_combustor_detail.hpp"

#include <AMReX.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PlotFileUtil.H>
#include <algorithm>
#include <cmath>
#include <climits>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace hundun;
using namespace hundun::detail;
namespace fs=std::filesystem;
using Point=std::array<double,3>;

bool agreed(bool ok) {
  int failed=!ok;
  ax::ParallelDescriptor::ReduceIntMax(failed);
  return !failed;
}

struct View {
  GasCase input;
  GasReaction configured;
  CartesianGeometryPlan geometry;
  MeshPatch patch;
  fs::path dest;
  ax::BoxArray boxes;
  ax::DistributionMapping owners;
  std::vector<Point> points;
  std::vector<std::string> names{"Density","Velocity","Pressure","Temperature","Mach",
                                 "TotalEnergyDensity","AMRProjection","AMRLevel","FluidFraction"};
  std::vector<double> y,partial,net;
  std::string species;
  int component{-1};
  MPI_Comm comm=ax::ParallelDescriptor::Communicator();
  int rank=ax::ParallelDescriptor::MyProc();
  int ranks=ax::ParallelDescriptor::NProcs();
  int width{},count{};
  bool legacy{},finest{},samples_only{},bounded{};
  Point low{},high{};
  Int3 offset{};
  // Clip only the display lattice. Plot and sample indices stay in the
  // original physical domain, even when this window cuts a coarse cell.
  bool window(CartesianMeshSpec& mesh) {
    if(mesh.kind!=GeometryKind::uniform || !input.areas.empty()) return false;
    int lo[3],hi[3];
    for(int d=0;d<3;++d) {
      if(!mesh_plane(mesh,d,low[d],lo[d]) || !mesh_plane(mesh,d,high[d],hi[d]) ||
         lo[d]>=hi[d]) return false;
    }
    const auto n=mesh.exact_cells;
    const auto l=mesh.lower,h=mesh.upper;
    const Real3 dx{(h.x-l.x)/n.x,(h.y-l.y)/n.y,(h.z-l.z)/n.z};
    offset={lo[0],lo[1],lo[2]};
    mesh.exact_cells={hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]};
    mesh.lower={l.x+lo[0]*dx.x,l.y+lo[1]*dx.y,l.z+lo[2]*dx.z};
    mesh.upper={l.x+hi[0]*dx.x,l.y+hi[1]*dx.y,l.z+hi[2]*dx.z};
    mesh.minimum_spacing=dx;
    return true;
  }
  double last_time=-1.;
  int last_step=-1;

  bool fraction_column() const {
    return input.amr.orifice.last || !input.fluid_marker.empty();
  }
  // Retain the eddy coefficient before a trailing gas fraction, even
  // without --rates. The fraction is also used to select wet probes.
  int fraction_slot() const {return width+int(input.reaction.pasr());}
  int rate_columns() const { return input.reaction.pasr()?4:2; }
  int rate_begin() const {
    return fraction_column()?fraction_slot()+1:input.amr.sample_begin(width);
  }
  bool load_points(const fs::path& path) {
    int size{};
    if(!rank) {
      std::ifstream in(path);
      Point p{};
      while(in>>std::ws && !in.eof()) {
        if(!(in>>p[0]>>p[1]>>p[2]) || points.size()>=std::size_t(INT_MAX/3)) {
          points.clear();
          break;
        }
        points.push_back(p);
      }
      size=int(points.size());
    }
    // The owner search and reductions must have the same shape on every rank.
    if(MPI_Bcast(&size,1,MPI_INT,0,comm)!=MPI_SUCCESS || size<=0) return false;
    points.resize(size);
    static_assert(sizeof(Point)==3*sizeof(double));
    return MPI_Bcast(points.data(),size*3,MPI_DOUBLE,0,comm)==MPI_SUCCESS;
  }

  bool setup(const fs::path& root,const fs::path& folder) {
    if(!agreed(bool(read_gas_case(root,input)) && input.amr.block)) return false;
    configured=input.reaction;
    dest=folder;
    const int ns=int(input.names.size())-1;
    y.resize(ns);
    partial.resize(ns);
    width=5+ns;
    for(const auto& name:input.names) names.push_back("Y_"+name);
    if(!input.areas.empty()) names.push_back("Area");
    if(input.amr.kapila) for(auto name:{"Alpha0","Alpha1","Temperature0","Temperature1"})
      names.push_back(name);
    if(input.amr.thermal_moment) names.push_back("UnresolvedInternalEnergy");
    if(!species.empty()) {
      const auto pos=std::find(input.names.begin(),input.names.end(),species);
      if(!input.grid.reaction || pos==input.names.end()) {
        if(!rank) std::cerr<<"Rates require active chemistry and a mechanism species: "<<species<<"\n";
        return false;
      }
      component=int(pos-input.names.begin());
      net.resize(input.names.size());
      names.push_back("HeatReleaseRate");
      names.push_back("ProductionRate_"+species);
      if(input.reaction.pasr()) {
        names.push_back("FiniteRateHeatReleaseRate");
        names.push_back("PaSRFraction");
      }
    }
    count=int(names.size())+2;
    if(samples_only) return !finest && !bounded && (!points.empty() || component>=0);
    // A regular, x-fast patch for each output rank, independent of the AMR owners.
    const GeometryBudget budget{1024*1024,2048+256*std::size_t(ns)};
    auto mesh=input.mesh;
    // Keep one lattice throughout a series, even when a regrid temporarily
    // removes all fine boxes. Dimensions of length one stay unrefined.
    finest=finest && input.amr.refined();
    if(finest) {
      if(!input.areas.empty() || mesh.kind!=GeometryKind::uniform) return false;
      auto& n=mesh.exact_cells;
      for(auto* size:{&n.x,&n.y,&n.z}) {
        const int r=input.amr.ratio(*size);
        if(*size>INT_MAX/r) return false;
        *size*=r;
      }
      mesh.minimum_spacing={(mesh.upper.x-mesh.lower.x)/n.x,(mesh.upper.y-mesh.lower.y)/n.y,
                            (mesh.upper.z-mesh.lower.z)/n.z};
    }
    if(bounded && !window(mesh)) return false;
    if(!CartesianGeometryCompiler::compile(comm,mesh,budget,geometry,patch)) return false;
    const auto b=patch.begin,n=patch.cells;
    const int i=b.x+offset.x,j=b.y+offset.y,k=b.z+offset.z;
    const int bounds[]={i,j,k,i+n.x-1,j+n.y-1,k+n.z-1};
    std::vector<int> all(6*ranks);
    if(MPI_Allgather(bounds,6,MPI_INT,all.data(),6,MPI_INT,comm)!=MPI_SUCCESS) return false;
    ax::BoxList list;
    ax::Vector<int> ids;
    for(int r=0;r<ranks;++r) {
      const auto* v=all.data()+6*r;
      list.push_back(ax::Box({v[0],v[1],v[2]},{v[3],v[4],v[5]}));
      ids.push_back(r);
    }
    boxes=ax::BoxArray(list);
    owners=ax::DistributionMapping(ids);
    return true;
  }

  bool matches(const fs::path& plot,const ax::PlotFileData& p) {
    input.reaction=configured;
    const auto n=input.mesh.exact_cells;
    const auto lo=input.mesh.lower,hi=input.mesh.upper;
    const int top=p.finestLevel();
    const auto& a=input.amr;
    if(p.spaceDim()!=3 || top>1 || p.levelStep(0)<=last_step || !(p.time()>last_time) ||
       p.probDomain(0)!=ax::Box({0,0,0},{n.x-1,n.y-1,n.z-1}) ||
       p.probLo()!=Point{lo.x,lo.y,lo.z} || p.probHi()!=Point{hi.x,hi.y,hi.z} ||
       p.nComp()!=width+a.pdf.extra(width)+(a.kapila?7:0)+int(fraction_column())+int(a.thermal_moment)
                   +int(input.reaction.pasr())) return false;
    if(top && (p.levelStep(1)!=p.levelStep(0) ||
       p.probDomain(1)!=ax::refine(p.probDomain(0),ax::IntVect(a.ratio(n.x),a.ratio(n.y),a.ratio(n.z)))))
      return false;
    for(int k=0;k<width;++k)
      if(p.varNames()[k]!=(k<5?gas_fields[k].name:"rho_"+input.names[k-5])) return false;
    if(component>=0) for(int f=0;f<a.pdf.fields;++f) {
      const auto label="field"+std::to_string(f+1)+"_d_rho_";
      const int slot=input.amr.sample_begin(width)+f*(width-4);
      for(int k=0;k<width-5;++k)
        if(p.varNames()[slot+k]!=label+input.names[k]) return false;
      if(p.varNames()[slot+width-5]!=label+"e") return false;
    }
    if(a.thermal_moment && p.varNames()[width]!="unresolved_internal_energy_J_m3") return false;
    if(a.kapila && p.varNames()[width+4]!="pressure_Pa") return false;
    if(fraction_column() && p.varNames().back()!="fluid_volume_fraction") return false;
    if(input.reaction.pasr() && p.varNames()[width]!="eddy_viscosity_Pa_s") return false;
    if(!fs::exists(plot/"Hundun")) {
      if(!rank && legacy) std::cerr<<"Unstamped plot; case identity unverified: "<<plot<<"\n";
      return legacy && (!input.grid.reaction || reaction_io::restore(input.reaction,{},true));
    }
    std::ifstream header(plot/"Hundun");
    std::string tag,unit;
    int version{},step{},levels{},cols{};
    std::uint64_t digest{},thermo{};
    double time{};
    if(!(header>>tag>>version>>unit>>digest>>thermo>>step>>time>>levels>>cols) ||
       tag!="HUNDUN_PLOT" || unit!="SI" || digest!=input.identity ||
       thermo!=input.gas.thermo().fingerprint() || step!=p.levelStep(0) ||
       time!=p.time() || levels!=top+1 || cols!=p.nComp()) return false;
    if(!input.grid.reaction) return version==1;
    if(version!=1 && version!=2) return false;
    std::string saved;
    if(version==2 && !std::getline(header>>std::ws,saved)) return false;
    return reaction_io::restore(input.reaction,saved,version==1);
  }

  // Decode the accepted cell mean. In particular do not average primitive
  // temperatures or compute a single-temperature pressure for separated input.
  bool sample(const ax::Array4<const double>& a,ax::IntVect i,int level,
              bool projection,double* v) {
    std::fill_n(v,count,0.);
    v[8]=projection;
    v[9]=level;
    v[10]=fraction_column()?a(i,fraction_slot()):1.;
    if(v[10]==0.) return true;
    const auto q=cell(a,i,{partial.data(),partial.size()},input.amr.thermal_moment);
    v[0]=q.density;
    v[1]=q.momentum_density.x/v[0];
    v[2]=q.momentum_density.y/v[0];
    v[3]=q.momentum_density.z/v[0];
    v[7]=a(i,4);
    if(input.amr.kapila) {
      StreamState s{};
      GasFace face{};
      face.density=v[0];
      face.velocity={v[1],v[2],v[3]};
      face.energy_density=v[7];
      for(int j=0;j<2;++j) {
        s.mass[j]=a(i,width+j);
        s.volume[j]=a(i,width+2+j);
      }
      if(!stream_pressure(input.gas.thermo(),input.amr.feed,s,face)) return false;
      v[4]=face.pressure_pa;
      v[5]=face.temperature_k;
      v[6]=std::hypot(v[1],v[2],v[3])/face.sound_speed;
      for(int j=0;j<2;++j) {
        v[count-4+j]=s.volume[j];
        v[count-2+j]=s.temp[j];
      }
      for(std::size_t k=0;k<y.size();++k) y[k]=partial[k]/v[0];
      if(!stream_fractions({y.data(),y.size()})) return false;
    } else {
      GasRecovery r{};
      r.primitive.fractions={y.data(),y.size()};
      if(!input.gas.recover(q,r)) return false;
      v[4]=r.primitive.pressure_pa;
      v[5]=r.primitive.temperature_k;
      v[6]=r.mach;
    }
    if(!input.areas.empty()) v[count-1]=.5*(input.areas[i[0]]+input.areas[i[0]+1]);
    double sum{};
    for(std::size_t k=0;k<y.size();++k) sum+=v[11+k]=y[k];
    v[11+y.size()]=1.-sum;
    if(input.amr.thermal_moment) v[12+y.size()]=a(i,width);
    if(component>=0) {
      const int offset=rate_begin();
      for(int k=0;k<rate_columns();++k) v[count-rate_columns()+k]=a(i,offset+k);
    }
    return true;
  }

  // Copy each coarse leaf as a constant over its volume. Replace covered
  // values before the EOS inversion. Keep only columns needed by sample().
  void raster(const ax::MultiFab& base,const ax::MultiFab& fine,
              const ax::IntVect& ratio,ax::MultiFab& fixed) const {
    const int cols=fixed.nComp();
    if(!finest) {
      fixed.ParallelCopy(base,0,0,cols);
      return;
    }
    // Only gather parents touched by this output rank. A parent split by
    // the display partition can supply children to more than one reader.
    ax::MultiFab parents(ax::coarsen(boxes,ratio),owners,cols,0);
    parents.ParallelCopy(base,0,0,cols);
    for(ax::MFIter m(fixed);m.isValid();++m) {
      const auto src=parents.const_array(m);
      const auto dst=fixed.array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto parent=ax::coarsen(it(),ratio);
        for(int k=0;k<cols;++k) dst(it(),k)=src(parent,k);
      }
    }
    if(fine.isDefined()) fixed.ParallelCopy(fine,0,0,cols);
  }

  bool write(const ax::PlotFileData& p,const ax::MultiFab& base,const ax::MultiFab& fine) {
    const auto n=patch.cells;
    const auto nx=std::size_t(n.x),ny=std::size_t(n.y),nz=std::size_t(n.z);
    const auto cells=nx*ny*nz;
    const auto step=std::uint64_t(p.levelStep(0));
    std::vector<double> values(count*cells),row(count);
    std::vector<SnapshotFieldSpec> specs;
    std::vector<SnapshotFieldView> fields;
    for(std::size_t k=0;k<names.size();++k) {
      const auto id=static_cast<FieldId>(k+1);
      const auto nc=std::uint8_t(k==1?3:1);
      specs.push_back({id,nc});
      const auto offset=k<2?k:k+2;
      const ConstFieldView v{values.data()+cells*offset,n,{},nc,nx,nx*ny,cells,0,id,step,id,1};
      fields.push_back({names[k],v,step});
    }
    RuntimeServiceCapacity cap[5];
    for(unsigned i=0;i<5;++i)
      cap[i]={static_cast<RuntimeServiceKind>(i),static_cast<StageId>(i+1),values.size()*sizeof(double),
              1024*1024+5*(nx+2)*(ny+2)*(nz+2)*(count+6)*sizeof(double),64};
    IoServicePlan plan;
    if(!agreed(bool(IoServicePlan::compile({specs.data(),specs.size()},{cap,5},cells,plan)))) return false;
    const auto shape=input.mesh.exact_cells;
    const ax::IntVect ratio(input.amr.ratio(shape.x),input.amr.ratio(shape.y),input.amr.ratio(shape.z));
    const int extra=component>=0?rate_columns():input.amr.kapila?4:0;
    ax::MultiFab fixed(boxes,owners,rate_begin()+extra,0);
    raster(base,fine,ratio,fixed);
    ax::iMultiFab mask;
    if(p.finestLevel())
      mask=ax::makeFineMask(boxes,owners,p.boxArray(1),finest?ax::IntVect(1):ratio,0,1);
    bool ok=true;
    for(ax::MFIter m(fixed);m.isValid();++m) {
      const auto data=fixed.const_array(m);
      const auto active=p.finestLevel()?mask.const_array(m):ax::Array4<const int>{};
      const auto box=m.validbox();
      for(ax::BoxIterator it(box);it.ok();++it) {
        if(!sample(data,it(),p.finestLevel()?active(it()):0,true,row.data())) {ok=false;break;}
        const auto index=box.index(it());
        for(int k=0;k<count;++k) values[k*cells+index]=row[k];
      }
    }
    if(!agreed(ok)) return false;
    CommittedOutputSnapshot frame{&geometry,patch,input.identity,plan.fingerprint(),p.time(),step,
                                  {fields.data(),fields.size()},true};
    frame.standalone_piece=true;
    return bool(VisitWriter::write_legacy(comm,dest/"Visit",plan,frame,nullptr));
  }

  bool probes(const ax::PlotFileData& p,const ax::MultiFab& base,const ax::MultiFab& fine) {
    if(points.empty()) return true;
    const auto origin=p.probLo();
    const auto size=points.size();
    std::vector<ax::IntVect> index(size);
    std::vector<int> level(size),hits(size);
    if(size>std::size_t(INT_MAX/count)) return false;
    std::vector<double> rows(size*count);
    for(std::size_t j=0;j<size;++j) {
      for(int l=p.finestLevel();l>=0;--l) {
        const auto dx=p.cellSize(l);
        for(int d=0;d<3;++d) {
          const auto x=points[j][d];
          if(!(x>=origin[d] && x<=p.probHi()[d])) return false;
          index[j][d]=std::min(p.probDomain(l).bigEnd(d),int((x-origin[d])/dx[d]));
        }
        if(p.boxArray(l).contains(index[j])) {level[j]=l;break;}
      }
    }
    for(int l=0;l<=p.finestLevel();++l) {
      if(std::find(level.begin(),level.end(),l)==level.end()) continue;
      const auto& src=l?fine:base;
      for(ax::MFIter m(src);m.isValid();++m) {
        for(std::size_t j=0;j<size;++j) if(level[j]==l && m.validbox().contains(index[j])) {
          if(sample(src.const_array(m),index[j],l,false,rows.data()+j*count)) ++hits[j];
        }
      }
    }
    ax::ParallelDescriptor::ReduceIntSum(hits.data(),int(size));
    for(int h:hits) if(h!=1) return false;
    ax::ParallelDescriptor::ReduceRealSum(rows.data(),int(rows.size()));
    bool ok=true;
    if(!rank) {
      std::ostringstream lines;
      lines<<std::setprecision(17);
      if(last_step<0) {
        lines<<"step,time_s,id,x_m,y_m,z_m,i,j,k,cx_m,cy_m,cz_m,Density,u,v,w";
        for(std::size_t k=2;k<names.size();++k) lines<<','<<std::quoted(names[k]);
        lines<<'\n';
      }
      for(std::size_t j=0;j<size;++j) {
        lines<<p.levelStep(0)<<','<<p.time()<<','<<j;
        for(double x:points[j]) lines<<','<<x;
        for(int d=0;d<3;++d) lines<<','<<index[j][d];
        const auto dx=p.cellSize(level[j]);
        for(int d=0;d<3;++d) lines<<','<<origin[d]+(index[j][d]+.5)*dx[d];
        for(int k=0;k<count;++k) lines<<','<<rows[count*j+k];
        lines<<'\n';
      }
      ok=output_write_file(dest/"probes.csv",lines.str(),last_step>=0);
    }
    return agreed(ok);
  }

  // Reconstruct the actual equal-mass samples, including formation energy.
  // Neither reacting the carrier nor reacting a restricted state is equivalent.
  bool local_rates(const ax::Array4<const double>& a,ax::IntVect i,double volume,
                   const ax::Array4<double>& out,int begin) {
    auto& heat=out(i,begin);
    auto& rate=out(i,begin+1);
    const int fields=std::max(1,input.amr.pdf.fields);
    heat=rate=0.;
    double reserve{};
    if(!sample_reserve(input,a,i,{partial.data(),partial.size()},{y.data(),y.size()},reserve))
      return false;
    for(int f=0;f<fields;++f) {
      const Span<double> buffer{partial.data(),partial.size()};
      const auto u=fields==1?cell(a,i,buffer,input.amr.thermal_moment):pdf_sample(a,i,input.amr.sample_begin(width)+f*(width-4),buffer,reserve);
      GasRecovery q{};
      q.primitive.fractions={y.data(),y.size()};
      double power{};
      const bool pasr=input.reaction.pasr();
      const auto site=pasr?ReactionSite{input.grid.transport,volume,u.density,a(i,width)}:ReactionSite{};
      ReactionRate raw;
      if(!input.gas.recover(u,q) ||
         !input.reaction.heat_rate(input.gas,q.primitive,power,{net.data(),net.size()},site,&raw)) return false;
      if(pasr) {
        out(i,begin+2)=raw.finite_rate;
        out(i,begin+3)=raw.fraction;
      }
      heat+=power/fields;
      rate+=net[component]/fields;
    }
    return std::isfinite(heat) && std::isfinite(rate);
  }

  bool rates(const ax::PlotFileData& p,ax::MultiFab& base,ax::MultiFab& fine,std::string& report) {
    const auto n=input.mesh.exact_cells;
    const ax::IntVect ratio(input.amr.ratio(n.x),input.amr.ratio(n.y),input.amr.ratio(n.z));
    ax::iMultiFab mask;
    if(p.finestLevel())
      mask=ax::makeFineMask(base.boxArray(),base.DistributionMap(),fine.boxArray(),ratio,1,0);
    const int offset=rate_begin();
    std::array<long double,6> sum{};
    for(int l=0;l<=p.finestLevel();++l) {
      auto& state=l?fine:base;
      const auto dx=p.cellSize(l);
      const double volume=dx[0]*dx[1]*dx[2];
      const bool covered=l<p.finestLevel();
      ax::MultiFab data(state.boxArray(),state.DistributionMap(),offset+rate_columns(),0);
      ax::MultiFab::Copy(data,state,0,0,offset,0);
      bool ok=true;
      for(ax::MFIter m(state);m.isValid();++m) {
        const auto a=state.const_array(m);
        const auto b=data.array(m);
        const auto valid=covered?mask.const_array(m):ax::Array4<const int>{};
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          const auto i=it();
          if(covered && !valid(i)) continue;
          const double fraction=fraction_column()?a(i,fraction_slot()):1.;
          if(!fraction) {
            for(int k=0;k<rate_columns();++k) b(i,offset+k)=0.;
            continue;
          }
          const double gas_volume=volume*fraction;
          if(!local_rates(a,i,gas_volume,b,offset)) {ok=false;break;}
          sum[0]+=1.;
          sum[1]+=gas_volume;
          sum[2]+=gas_volume*a(i,0);
          sum[3]+=gas_volume*pdf_component(a,i,5,width-5,component,a(i,0));
          sum[4]+=gas_volume*b(i,offset);
          sum[5]+=gas_volume*b(i,offset+1);
        }
      }
      if(!agreed(ok)) return false;
      state=std::move(data);
    }
    // This is a volume restriction of the *rates*. Probes use unmodified leaf rates.
    if(p.finestLevel()) ax::average_down(fine,base,offset,rate_columns(),ratio);
    double totals[6]{};
    std::copy(sum.begin(),sum.end(),totals);
    ax::ParallelDescriptor::ReduceRealSum(totals,6);
    if(!rank) {
      std::ostringstream out;
      if(last_step<0)
        out<<"step,time_s,species,is_closure,leaf_cells,volume_m3,mass_kg,species_mass_kg,heat_release_W,"
             "net_production_kg_s\n";
      out<<std::setprecision(17)<<p.levelStep(0)<<','<<p.time()<<','<<std::quoted(species)
         <<','<<int(component==width-5);
      for(double x:totals) out<<','<<x;
      report=out.str()+"\n";
    }
    return true;
  }

  bool frame(const fs::path& plot) {
    if(!agreed(fs::is_regular_file(plot/"Header"))) return false;
    ax::PlotFileData p(plot.string());
    if(!agreed(matches(plot,p))) return false;
    auto base=p.get(0);
    ax::MultiFab fine;
    if(p.finestLevel() && (finest || !points.empty() || component>=0)) fine=p.get(1);
    std::string sources;
    if(component>=0 && !rates(p,base,fine,sources)) return false;
    if((!samples_only && !write(p,base,fine)) || !probes(p,base,fine)) return false;
    if(component>=0 && !agreed(rank || output_write_file(dest/"sources.csv",sources,last_step>=0)))
      return false;
    last_time=p.time();
    last_step=p.levelStep(0);
    if(!rank) std::cout<<"Fixed visualization only: step "<<last_step<<" levels "<<p.finestLevel()+1
                       <<" samples "<<points.size()<<"\n";
    return true;
  }
};

bool convert(int argc,char** argv) {
  View job;
  if(argc<4) return false;
  int next=3;
  while(next<argc) {
    const std::string arg=argv[next];
    if(arg=="--finest") {job.finest=true;++next;}
    else if(arg=="--samples-only") {job.samples_only=true;++next;}
    else if(arg=="--bounds-m" && !job.bounded && next+6<argc) {
      job.bounded=true;
      for(int i=0;i<6;++i) {
        const std::string text=argv[++next];
        std::istringstream field(text);
        double x;
        if(!(field>>x) || !std::isfinite(x) || !field.eof()) return false;
        (i<3?job.low:job.high)[i%3]=x;
      }
      ++next;
    } else if(arg=="--allow-unstamped") {job.legacy=true;++next;}
    else if(arg=="--rates" && next+1<argc) {
      if(!job.species.empty() || !argv[next+1][0]) return false;
      job.species=argv[next+1];
      next+=2;
    } else if(arg=="--points" && next+1<argc) {
      if(!job.points.empty() || !job.load_points(argv[next+1])) return false;
      next+=2;
    } else break;
  }
  if(next>=argc || !job.setup(argv[1],argv[2])) return false;
  bool ready=true;
  std::string receipt;
  if(!job.rank) {
    try {
      receipt=projected_case_inputs(argv[1],argc-next,argv+next);
    } catch(const std::exception& e) {
      std::cerr<<"CASE_INPUTS "<<e.what()<<"\n";
      ready=false;
    }
    std::error_code error;
    std::ostringstream selection;
    if(job.bounded) {
      selection<<std::setprecision(17)<<"Display bounds [m], lower xyz followed by upper xyz:";
      for(double x:job.low) selection<<' '<<x;
      for(double x:job.high) selection<<' '<<x;
      selection<<". Probes and integrated sources retain the original domain.\n";
    }
    ready=ready && fs::create_directories(job.dest,error) && !error &&
          output_write_file(job.dest/"PROJECTION.txt",job.samples_only?
            "Leaf samples and requested domain integrals only. No raster or restart. SI.\n":
            selection.str()+std::string(job.finest?
              "Finest configured lattice in SI. No restart data. AMRLevel=1 is fine, "
              "AMRLevel=0 repeats the coarse leaf without interpolation.\n":
              "Base grid visualization in SI. No restart data. AMRLevel marks finer coverage.\n")+
            (job.component<0?"":job.finest?
             "HeatReleaseRate [W/m3] and net ProductionRate [kg/(m3 s)] are instantaneous leaf rates.\n":
             "HeatReleaseRate [W/m3] and net ProductionRate [kg/(m3 s)] "
             "are instantaneous leaf rates averaged by volume.\n"));
  }
  if(!agreed(ready)) return false;
  for(;next<argc;++next) if(!job.frame(argv[next])) {
    if(!job.rank) std::cerr<<"Could not export "<<argv[next]<<"\n";
    return false;
  }
  // Only attach after native identity, time and thermodynamics checks
  // for every frame. Legacy or partially recorded series stay unrecorded.
  if(!job.rank && !receipt.empty())
    ready=output_write_file(job.dest/"case_inputs.json",receipt);
  return agreed(ready);
}
}  // namespace

int main(int argc,char** argv) {
  auto* runtime=amrex::Initialize(argc,argv,false);
  bool ok=convert(argc,argv);
  if(!ok && amrex::ParallelDescriptor::IOProcessor())
    std::cerr<<"Usage: amr_view CASE NEW_DIR [--samples-only | [--finest] [--bounds-m X0 Y0 Z0 X1 Y1 Z1]] [--points XYZ_FILE] [--rates SPECIES] [--allow-unstamped] PLOT ...\n"
             <<"Check case identity, input order, sample coordinates and new directory.\n";
  amrex::Finalize(runtime);
  return ok?0:1;
}
