// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_samples_detail.hpp"
#include "app_step_detail.hpp"
#include "io_coast_case_detail.hpp"
#include "io_coast_detail.hpp"
#include "chem_coast_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace hundun::detail {
namespace {
namespace fs=std::filesystem;
using Samples=CoastSamples;

double next(int step,int period) {
  return period>0 ? double(step-step%period)+period : 0.;
}

struct Values {
  const float *velocity,*t,*p,*x,*heat,*hdot;
  const double* weight;
  int components,fields,fuel,second;
  explicit Values(CoastBlock& a) :
    velocity(a.f("f")),t(a.f("temp")),p(a.f(a.acoustic?"absolute_p":"p")),
    x(a.f("fsc")),heat(a.has("heat_fg") ? a.f("heat_fg") : nullptr),
    hdot(a.f("field_hdot")),weight(a.d("wm")),components(a.pdf.components),
    fields(a.pdf.fields),fuel(a.liquid ? a.pdf.inverse.at(6) : int(JlSpecies::ch4)),second(-1) {
    if (a.has("inlet_blend")) {
      if (a.f("inlet_blend")[fuel]>0) second=JlSpecies::h2;
      else fuel=JlSpecies::h2;
    }
  }
  std::array<double,Samples::width> read(int cell,int n) const {
    const auto* mole=x+components*cell;
    double y=mole[fuel]*weight[fuel];
    if (second>=0) y+=mole[second]*weight[second];
    double q=0.;
    if (heat) q=heat[cell];
    else {
      for (int j=1;j<=fields;++j) q+=hdot[cell*(fields+1)+j];
      q/=fields;
    }
    return {velocity[cell],velocity[cell+n],velocity[cell+2*n],t[cell],p[cell],y,q};
  }
};

// Nearest owned fluid centre. Ties are resolved by rank then local index.
// Reject requests beyond the local cell diagonal instead of extrapolating.
Samples::Location locate(CoastBlock& a,const std::array<double,3>& xyz) {
  struct Candidate { double d; int rank; } local{std::numeric_limits<double>::max(),a.rank},best{};
  const auto* fluid=a.f("imbflag_real");
  const float* r[]={a.f("x"),a.f("y"),a.f("z")};
  int cell=-1;
  a.each([&](int p,int,int,int) {
    if (fluid[p]!=1) return;
    double square=0;
    for (int d=0;d<3;++d) {
      const double v=xyz[d]-r[d][p];
      square+=v*v;
    }
    if (square<local.d) { local.d=square; cell=p; }
  });
  if (MPI_Allreduce(&local,&best,1,MPI_DOUBLE_INT,MPI_MINLOC,a.comm)!=MPI_SUCCESS)
    throw std::runtime_error("probe location reduction");
  if (a.rank==best.rank) {
    if (cell<0) throw std::runtime_error("no fluid cell for probe");
    double diagonal=0.;
    for (int offset:{1,a.sy,a.sz}) {
      double h=0.;
      for (int sign:{-1,1}) {
        double length=0.;
        for (auto* coord:r) {
          const double delta=double(coord[cell+sign*offset])-coord[cell];
          length+=delta*delta;
        }
        h=std::max(h,length);
      }
      diagonal+=h;
    }
    if (local.d>diagonal) cell=-1;
  }
  return {best.rank,cell,std::sqrt(best.d)};
}

void write_probe(const fs::path& file,CoastBlock& a,const CaseConfig& c,const Values& v,
                 Samples::Location location,double count,bool initial,bool require_previous,
                 const ProbeReading* supplied) {
  const int p=location.cell;
  if (fs::is_symlink(file)) throw std::runtime_error("invalid probe link");
  const bool existing=fs::exists(file);
  if (require_previous && !existing) throw std::runtime_error("missing requested probe history");
  if (!initial && !existing) throw std::runtime_error("lost active probe log");
  if (initial && existing) {
    std::ifstream in(file);
    std::string line;
    int last=-1;
    if (!std::getline(in,line) || line.rfind("step,",0)!=0)
      throw std::runtime_error("invalid probe header");
    while (std::getline(in,line)) {
      const int n=std::stoi(line);
      if (n<=last || n>=c.step) throw std::runtime_error("duplicate or future probe step");
      last=n;
    }
    if (!in.eof() || last<0) throw std::runtime_error("cannot append probe history");
  }
  std::ofstream out(file,std::ios::app);
  if (!existing)
    out<<"step,time_s,sample,rank,local_cell,x_m,y_m,z_m,distance_m,u_m_s,v_m_s,w_m_s,T_K,"
          "p_Pa,Y_fuel,heat_W_m3,rho_kg_m3,pressure_kind\n";
  out<<std::setprecision(17)<<c.step<<','<<c.time<<','<<count<<','<<a.rank<<','<<p<<','
     <<a.f("x")[p]<<','<<a.f("y")[p]<<','<<a.f("z")[p]<<','<<location.distance;
  if (supplied) {
    for (double value:supplied->value) out<<','<<value;
    out<<','<<supplied->density;
  } else {
    for (double value:v.read(p,a.n)) out<<','<<value;
    out<<','<<(a.acoustic ? a.d("acoustic_mass")[p] : double(a.f("rho")[p]));
  }
  out<<','<<(a.fixed_pressure() ? "gauge" : "absolute")<<'\n';
  out.close();
  if (!out) throw std::runtime_error("cannot write probe sample");
}
} // namespace

void CoastSamples::bind(CoastBlock& a,const CoastCase& in) {
  if (!in.turbstat && !in.probe) return;
  const auto add=[&](const char* key,std::size_t n) {
    auto& field=a.arrays[key];
    if (!field.shape[0]) {
      field.allocate<double>(n);
      a.saved.emplace_back(key);
    } else if (field.shape!=std::array<int,8>{8,1,1,int(n)}) {
      throw std::runtime_error("statistics extent mismatch");
    }
  };
  add("sample_clock",header+3*in.probes.size());
  const std::size_t cells=std::size_t(a.nx)*a.ny*a.nz;
  if (in.turbstat) add("sample_cells",stride*cells);
  if (in.turbread) {
    add("sample_origin",8);
    add("sample_species",2*a.pdf.species*cells);
    add("sample_initial",3*cells);
    if (in.spray()) add("sample_magnitude",cells);
  }
}

bool CoastSamples::open(CoastBlock& a,const CoastCase& in,const CaseConfig& c,bool resumed) {
  if (!in.turbstat && !in.probe) return !a.has("sample_clock");
  bool ok=true;
  const bool fresh=!a.has("sample_clock");
  try {
    bind(a,in);
    auto* clock=a.d("sample_clock");
    if (fresh) {
      if (in.turbread) {
        if (resumed) throw std::runtime_error("checkpoint has no continued statistics");
        read_prior(a,in,c.step);
      }
      clock[step]=c.step;
      clock[time]=c.time;
      clock[next_plot]=next(c.step,in.stepplot);
      clock[next_probe]=next(c.step,in.probe ? in.probe_step : 0);
      clock[start]=in.turbstat ? in.statistics_start_step : -1;
      clock[plot_interval]=in.stepplot;
      clock[probe_interval]=in.probe ? in.probe_step : 0;
      clock[points]=double(in.probes.size());
      int n=header;
      for (const auto& xyz:in.probes) for (double v:xyz) clock[n++]=v;
    }
    if (in.turbread) {
      const auto* origin=a.d("sample_origin");
      if (!(origin[0]>0.) || !std::isfinite(origin[0]) || origin[1]+clock[count]!=c.step)
        throw std::runtime_error("statistics origin clock mismatch");
    } else if (a.has("sample_origin")) {
      throw std::runtime_error("restored statistics require turbread");
    }
    if (clock[step]!=c.step || clock[time]!=c.time || clock[points]!=double(in.probes.size()) ||
        clock[start]!=(in.turbstat ? in.statistics_start_step : -1) ||
        clock[plot_interval]!=in.stepplot || clock[probe_interval]!=(in.probe ? in.probe_step : 0) ||
        clock[next_probe]!=next(c.step,in.probe ? in.probe_step : 0) ||
        clock[next_plot]!=next(c.step,in.stepplot) || !std::isfinite(clock[duration]) ||
        clock[duration]<0 || clock[count]<0 || clock[probes]<0 ||
        (clock[count]>0 && (clock[first]+clock[count]-1!=c.step || !(clock[duration]>0))))
      throw std::runtime_error("statistics checkpoint clock or controls");
    int n=header;
    for (const auto& xyz:in.probes) for (double v:xyz)
      if (clock[n++]!=v) throw std::runtime_error("probe coordinates changed");
    locations.reserve(in.probes.size());
    if (!a.rank)
      std::printf("SAMPLES origin=%s step=%d count=%.0f duration_s=%.17g probes=%.0f\n",
                  fresh ? (in.turbread ? "coast_statistics" : resumed ? "legacy_no_moments" : "physical_import") : "native",
                  c.step,clock[count],clock[duration],clock[probes]);
  } catch (const std::exception& e) {
    std::fprintf(stderr,"samples rank=%d %s\n",a.rank,e.what());
    ok=false;
  }
  if (!a.minimum(ok ? 1.f : 0.f) || a.minimum(float(fresh))!=a.maximum(float(fresh))) return false;
  if (in.turbread) {
    const auto* o=a.d("sample_origin");
    if (a.minimum(float(o[0]))!=a.maximum(float(o[0]))) return false;
    double negatives[3]{},peak[3]{};
    MPI_Reduce(o+2,negatives,3,MPI_DOUBLE,MPI_SUM,0,a.comm);
    MPI_Reduce(o+5,peak,3,MPI_DOUBLE,MPI_MAX,0,a.comm);
    if (!a.rank)
      std::printf("PRIOR step=%.0f duration_s=%.17g mean_s=%.17g favre_s=%.17g "
                  "pressure_prior=%d negative_raw=%.0f,%.0f,%.0f peak=%.10g,%.10g,%.10g\n",
                  o[1],o[0],o[0]+a.d("sample_clock")[duration],a.d("sample_clock")[duration],
                  int(!a.acoustic),negatives[0],negatives[1],negatives[2],peak[0],peak[1],peak[2]);
  }
  for (const auto& xyz:in.probes) {
    try {
      const auto point=locate(a,xyz);
      if (point.owner==a.rank && point.cell<0) throw std::runtime_error("probe outside fluid mesh");
      locations.push_back(point);
    } catch (const std::exception& e) {
      std::fprintf(stderr,"probe rank=%d %s\n",a.rank,e.what());
      ok=false;
    }
    if (!a.minimum(ok ? 1.f : 0.f)) return false;
  }
  return true;
}

bool CoastSamples::sample(CoastBlock& a,const CoastCase& in,const CaseConfig& c,
                          const fs::path& root,const std::vector<ProbeReading>* readings) {
  if (!in.turbstat && !in.probe) return true;
  bool ok=true;
  try {
    auto* clock=a.d("sample_clock");
    if (c.step!=clock[step]+1 || !(a.dt>0) || c.time<float(clock[time]))
      throw std::runtime_error("discontinuous sample interval");
    if (readings && (in.turbread || readings->size()!=locations.size()))
      throw std::runtime_error("incompatible device sample");
    const Values values(a);
    if (in.turbstat && c.step>=in.statistics_start_step) {
      const auto* rho=a.f("rho");
      const auto* mass=a.acoustic ? a.d("acoustic_mass") : nullptr;
      const auto* fluid=a.f("imbflag_real");
      auto* rows=a.d("sample_cells");
      const double dt=a.dt,elapsed=clock[duration]+dt;
      const double history=in.turbread ? a.d("sample_origin")[0] : 0.;
      auto* species=in.turbread ? a.d("sample_species") : nullptr;
      auto* initial=in.turbread ? a.d("sample_initial") : nullptr;
      auto* wall=in.turbread ? a.f("fstat") : nullptr;
      auto* magnitude=in.turbread && in.spray() ? a.d("sample_magnitude") : nullptr;
      const int ns=a.pdf.species;
      if (!readings) a.each([&](int p,int i,int j,int k) {
        if (fluid[p]!=1) return;
        const auto cell=std::size_t(i+a.nx*(j+a.ny*k));
        double* row=rows+stride*cell;
        const auto x=values.read(p,a.n);
        const double w=dt*(mass ? mass[p] : double(rho[p]));
        if (!(w>0. && std::isfinite(w))) throw std::runtime_error("invalid statistics density");
        row[density_time]+=w;
        // Right-endpoint rule. Use accepted dt, not differences of the
        // rounded absolute clock. Each mean has its own central moment.
        for (int d=0;d<width;++d) {
          if (!std::isfinite(x[d])) throw std::runtime_error("invalid statistics sample");
          const bool new_mean=(d==pressure && a.acoustic) || (d==power && magnitude);
          const double total=elapsed+(new_mean ? 0. : history);
          if (d==power && magnitude)
            magnitude[cell]+=(std::abs(x[d])-magnitude[cell])*(dt/(history+elapsed));
          if (initial && (d==pressure || d==power)) {
            // Neither pressure nor power has an archived second moment.
            auto& avg=initial[3*cell+(d==pressure ? 1 : 2)];
            const double delta=x[d]-avg;
            avg+=delta*(dt/elapsed);
            row[moment+d]+=dt*delta*(x[d]-avg);
            row[mean+d]+=(x[d]-row[mean+d])*(dt/total);
          } else {
            update(x[d],dt,total,row[mean+d],row[moment+d]);
          }
          update(x[d],w,row[density_time],row[favre+d],row[mass_moment+d]);
        }
        if (species) {
          for (int d=0;d<3;++d) wall[p+d*a.n]=float(row[mean+d]);
          auto* mix=species+2*ns*cell;
          const float* mole=values.x+p*values.components;
          for (int s=0;s<ns;++s) {
            const double y=mole[s]*values.weight[s];
            const double delta=y-mix[s];
            mix[s]+=delta*(dt/(history+elapsed));
            mix[s+ns]+=dt*delta*(y-mix[s]);
          }
        }
      });
      if (clock[count]==0.) clock[first]=c.step;
      clock[duration]=elapsed;
      ++clock[count];
    }
    if (in.probe && c.step==clock[next_probe]) {
      const auto dir=root/"Probes";
      if (fs::is_symlink(dir)) throw std::runtime_error("invalid probe directory");
      ++clock[probes];
      for (std::size_t i=0;i<locations.size();++i) if (a.rank==locations[i].owner) {
        fs::create_directories(dir);
        const auto file=dir/("probe-"+std::to_string(101+i).substr(1)+".csv");
        write_probe(file,a,c,values,locations[i],clock[probes],initial,in.read_probes,
                    readings ? &(*readings)[i] : nullptr);
      }
      initial=false;
      clock[next_probe]+=in.probe_step;
    }
    if (c.step==clock[next_plot]) clock[next_plot]+=in.stepplot;
    clock[step]=c.step;
    clock[time]=c.time;
    if (!a.rank) std::printf("SAMPLES step=%d first=%.0f count=%.0f duration_s=%.17g "
        "probes=%.0f next_probe=%.0f next_plot=%.0f\n",c.step,clock[first],clock[count],
        clock[duration],clock[probes],clock[next_probe],clock[next_plot]);
  } catch (const std::exception& e) {
    std::fprintf(stderr,"sample rank=%d step=%d %s\n",a.rank,c.step,e.what());
    ok=false;
  }
  return a.minimum(ok ? 1.f : 0.f)>0;
}
} // namespace hundun::detail
#endif
