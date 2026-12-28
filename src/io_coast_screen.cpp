// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#include "io_coast_screen_detail.hpp"
#include "device_resident_detail.hpp"
#include "device_monitor_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "chem_coast_detail.hpp"
#include "io_coast_spray_detail.hpp"
#include "io_coast_detail.hpp"
#include "flow_step_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace hundun::detail {
namespace {

namespace fs = std::filesystem;
constexpr const char* labels[] = {
    "Velocity_U","Velocity_V","Velocity_W","Mach","Pressure[kPa]",
    "Temperature","Fuel_Y","O2_Y","c_dot","HeatRelease"};
constexpr int fields = sizeof(labels)/sizeof(labels[0]);
constexpr int locations = 8*fields;
using Samples = std::array<float,locations+2>;

template<class... Args>
void line(std::ostream& os, const char* format, Args... args) {
  char buffer[1024];
  int len = std::snprintf(buffer,sizeof buffer,format,args...);
  if (len<0 || std::size_t(len)>=sizeof buffer) throw std::runtime_error("COAST log width");
  os.write(buffer,len);
  os.put('\n');
}

fs::path directory(const fs::path& root, const fs::path& sub) {
  if (sub.is_absolute()) throw std::runtime_error("log directory must be relative");
  auto dir = root;
  for (const auto& name : sub) {
    if (name=="..") throw std::runtime_error("log path outside output root");
    if (name.empty() || name==".") continue;
    dir /= name;
    if (fs::is_symlink(dir)) throw std::runtime_error("log directory is a link");
  }
  fs::create_directories(dir);
  return dir;
}

// An existing log may contain several completed execution windows. A restart
// in the middle of the last window needs a separate output directory.
void append_log(std::ofstream& stream, const fs::path& path, int initial, bool timing) {
  if (fs::is_symlink(path)) throw std::runtime_error("refusing log symlink");
  if (fs::exists(path)) {
    if (!fs::is_regular_file(path)) throw std::runtime_error("invalid log file");
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot read existing log");
    int last=-1;
    std::string row;
    while (std::getline(input,row)) {
      int step;
      if (timing) {
        if (std::sscanf(row.c_str(),"%d",&step)==1) last=step;
      } else if (std::sscanf(row.c_str(),"COAST DOMAIN MASS BALANCE step=%d",&step)==1) {
        last=step;
      }
    }
    if (input.bad() || last>initial)
      throw std::runtime_error("existing log unreadable or ahead of restart");
  }
  stream.open(path,std::ios::out|std::ios::app);
  if (!stream) throw std::runtime_error("cannot append log");
}

struct Budget : device::BudgetOrder {
  static_assert(fields==device::Observation::fields);
  std::array<double,nq> sums{};
  std::array<float,nf> flows{};
  int owners{};
  Samples sample{};
  bool valid{true};
};

// The validated branch uses JL4 specific mole numbers in the order
// CH4, O2, CO2, CO, H2O, H2, N2. Evaluate the progress rate in FP32.
float progress(const double* rate) {
  float product = float(rate[JlSpecies::co2])+float(rate[JlSpecies::co]);
  product += float(rate[JlSpecies::h2o])/2.f;
  return .5f*(product/2.f-float(rate[JlSpecies::ch4]));
}

Budget sample(CoastBlock& a, float immersed) {
  using B=Budget;
  B b;
  auto& sums=b.sums;
  auto& flows=b.flows;
  auto& loc=b.sample;
  const auto* rho=a.f("rho"), *vol=a.f("ajc"), *mask=a.f("imbflag_real");
  const auto* inventory=a.acoustic ? a.d("acoustic_mass") : nullptr;
  const auto* committed_rate=a.acoustic ? a.d("storage_trial") : nullptr;
  const auto* rdot=a.d("rdot"), *wm=a.d("wm");
  const auto* blend=a.has("inlet_blend") ? a.f("inlet_blend") : nullptr;
  const int fuel=a.shared ? a.shared->fuel : a.liquid ? a.pdf.inverse.at(6) : int(JlSpecies::ch4);
  const int oxygen=a.shared ? a.shared->oxygen : a.liquid ? a.pdf.inverse.at(4) : int(JlSpecies::o2);
  const bool carbon=!blend || blend[JlSpecies::ch4]>0.f;
  const auto fuel_mass=[&](const auto* x) {
    const auto ch4=carbon ? x[fuel]*float(wm[fuel]) : 0.f;
    return blend ? ch4+x[JlSpecies::h2]*float(wm[JlSpecies::h2]) : ch4;
  };
  const auto* derivative=a.f("drhodp"), *rate=a.f("drhodt");
  const auto* t=a.f("temp"), *press=a.f(a.acoustic ? "absolute_p" : "p");
  const auto* f=a.f("f"), *mean=a.f("fsc");
  const auto* heat=a.has("heat_fg") ? a.f("heat_fg") : nullptr;
  const auto* hdot=a.f("field_hdot");
  const auto* owner=a.i("inlet");
  const auto* x=a.f("x"), *y=a.f("y"), *z=a.f("z");
  const float* flux[]={a.f("gi"),a.f("gj"),a.f("gk")};
  const int stride[]={1,a.sy,a.sz};
  flows[B::immersed]=immersed;
  loc[locations]=float(a.nx*a.ny*a.nz);
  for (int k=0;k<fields;++k) {
    loc[8*k]=-std::numeric_limits<float>::max();
    loc[8*k+4]=std::numeric_limits<float>::max();
  }
  a.each([&](int p,int i,int j,int k) {
    if (mask[p]!=1.f) return;
    ++loc[locations+1];
    const double volume=std::abs(vol[p]);
    const double mass=(inventory ? inventory[p] : double(rho[p]))*volume;
    if (inventory && !(mass>0. && press[p]>0.f)) b.valid=false;
    sums[B::mass]+=mass;
    const float* gi=flux[0], *gj=flux[1], *gk=flux[2];
    const double divergence=(double(gi[p+1])-gi[p])+(double(gj[p+a.sy])-gj[p])+
                            (double(gk[p+a.sz])-gk[p]);
    if (!(volume>0.)) { b.valid=false; return; }
    // The spray source is an integrated parcel loss on a ONE-halo
    // lattice. Flux and storage use the TWO-halo carrier address.
    const int qcell=i+1+(a.nx+2)*(j+1+(a.ny+2)*(k+1));
    const double vapor=a.liquid ? -double(a.liquid->mass_kg_s[qcell]) : 0.;
    sums[B::vapor]+=vapor;
    const double continuity=((committed_rate ? committed_rate[p] : double(rate[p]))+
                             divergence/double(vol[p]))*volume-vapor;
    sums[B::signed_rate]+=continuity;
    sums[B::absolute_rate]+=std::abs(continuity);
    if (owner[p]) {
      ++b.owners;
      sums[B::owner_mass]+=mass;
      // The immersed feed occupies the lower y face of its owner. Use
      // the accepted flux for storage, and retain the independent target.
      if (inventory && mask[p-a.sy]<.5f) sums[B::face_fuel]+=gj[p];
      sums[B::net]+=inventory ? divergence :
          double(gi[p+1]-gi[p]+gj[p+a.sy]-gj[p]+gk[p+a.sz]-gk[p]);
      for (int d=0;d<3;++d) {
        if (mask[p+stride[d]]>=.5f) sums[B::fluid]+=flux[d][p+stride[d]];
        if (mask[p-stride[d]]>=.5f) sums[B::fluid]-=flux[d][p];
      }
    }
    float q{};
    if (heat) q=heat[p];
    else {
      for (int j=1;j<=a.pdf.fields;++j) q+=hdot[a.pdf.groups*p+j];
      q/=float(a.pdf.fields);
    }
    flows[B::power]+=q*std::abs(vol[p]);
    const float u=f[p],v=f[p+a.n],w=f[p+2*a.n];
    const float mach=std::sqrt(u*u+v*v+w*w)*std::sqrt(derivative[p]);
    const auto* source=rdot+a.pdf.components*p;
    // Use net disappearance of injected species for H2-containing blends.
    // JL4 can also form H2, so retain negative local consumption.
    const float cdot=(a.liquid || a.shared) ? -float(source[fuel]) : blend ? -float(source[JlSpecies::h2]+(carbon ? source[JlSpecies::ch4] : 0.))
                            : progress(source);
    if (blend || a.liquid || a.shared) sums[B::fuel_loss]-=mass*fuel_mass(source);
    const float values[]={u,v,w,mach,press[p],t[p],fuel_mass(mean+a.pdf.components*p),
                          mean[a.pdf.components*p+oxygen]*float(wm[oxygen]),cdot,q};
    for (int k=0;k<fields;++k) {
      const float value=values[k];
      if (!std::isfinite(value)) { b.valid=false; continue; }
      for (int j : {8*k,8*k+4}) {
        if ((j==8*k && value>loc[j]) || (j!=8*k && value<loc[j])) {
          loc[j]=value;
          loc[j+1]=x[p]; loc[j+2]=y[p]; loc[j+3]=z[p];
        }
      }
    }
  });

  // Prescribed inlets have a zero pressure-correction jump. The outlet
  // must instead be integrated from the accepted, corrected face fluxes.
  const auto bc=predictor_boundary(a);
  bc.faces([&](int side,int i,int p,int q,int mark) {
    const bool in=mark==-1 || mark==-10 || mark==-12;
    const bool out=mark==-2 || mark==-6 || mark==-60 || mark==-62;
    if (!in && !out) return;
    const float inward=side%2 ? -flux[side/2][q] : flux[side/2][p];
    if (bc.fluid[p]==1) {
      if (in) {
        flows[B::inlet]+=inward;
        if (inventory) sums[B::face_inlet]+=inward;
      }
      else sums[B::outlet]-=double(inward);
    }
    if (a.liquid || a.shared) {
      if (bc.fluid[p]==1) {
        // The spray deck has an air-only inlet. Reverse outlet flow
        // retains its signed vapor flux.
        if (in) flows[B::fuel_in]+=inward*fuel_mass(bc.data[side]+bc.fields*i+6);
        else flows[B::fuel_out]-=inward*fuel_mass(mean+a.pdf.components*q);
      }
      return;
    }
    if (in) {
      const auto* prescribed=bc.data[side]+bc.fields*i+6;
      float fuel=blend ? fuel_mass(prescribed) : prescribed[JlSpecies::ch4];
      if (std::abs(fuel)<=1.e-30f) fuel=blend ? fuel_mass(mean+a.pdf.components*q) : mean[a.pdf.components*q+JlSpecies::ch4];
      flows[B::fuel_in]+=inward*fuel;
    } else flows[B::fuel_out]-=inward*(blend ? fuel_mass(mean+a.pdf.components*q) : mean[a.pdf.components*q+JlSpecies::ch4]);
  });
  for (double v:sums) b.valid=b.valid && std::isfinite(v);
  for (float v:flows) b.valid=b.valid && std::isfinite(v);
  return b;
}

void print_extrema(std::ostream& out, const std::vector<float>& all, int ranks, bool compressible) {
  auto rank=[&](int i) { return all.data()+std::size_t(i)*(locations+2); };
  const std::string rule(88,'-');
  out<<rule<<"\n Field extrema\n";
  for (int k=0;k<fields;++k) {
    if (!compressible && k==3) continue;  // Fixed EOS has no acoustic derivative.
    for (int off:{0,4}) {
      const float* best=nullptr;
      for (int r=0;r<ranks;++r) {
        if (!rank(r)[locations+1]) continue;
        const float* candidate=rank(r)+8*k+off;
        // The first local cell wins. A tie across ranks selects the last domain.
        if (!best || (off ? *candidate<=*best : *candidate>=*best)) best=candidate;
      }
      if (!best) throw std::runtime_error("no active cells for extrema");
      line(out,k==9 ? " %s %18s %12.4E x %9.5f y %9.5f z %9.5f"
                    : " %s %18s %12.5f x %9.5f y %9.5f z %9.5f",
           off ? "min" : "max",labels[k],k==4 ? .001f*best[0] : best[0],
           best[1],best[2],best[3]);
    }
  }
}

void print_load(std::ostream& out, const std::vector<float>& all, int ranks) {
  for (int k:{0,1}) {
    double sum{},low=std::numeric_limits<double>::max(),high{};
    for (int rank=0;rank<ranks;++rank) {
      double n=all[std::size_t(rank)*(locations+2)+locations+k];
      low=std::min(low,n); high=std::max(high,n); sum+=n;
    }
    if (!(sum>0.)) throw std::runtime_error("empty domain");
    line(out," load_%s min/mean/max %#10.0f %#10.0f %#10.0f  imb %7.3f",
         k ? "fluid" : "cells",low,sum/ranks,high,high/(sum/ranks));
  }
}

void print_equations(std::ostream& out, const PdfPlan& plan, const std::vector<FlowSweep>& flow,
                     const std::vector<PdfResult>& pdf) {
  if (!pdf.empty()) {
    if (pdf.size()!=std::size_t(plan.equations)) throw std::runtime_error("incomplete PDF history");
    const auto width=std::size_t(plan.components);
    out<<"Field=  1\n";
    // Field zero advances twice before field one. The original printout
    // reads field one's residual register after its second pass.
    for (int j=0;j<plan.components;++j) {
      const auto& row=pdf[(2*plan.passes-1)*width+j];
      line(out," nv=%12d  ncycl in cgstab =%12u  error= %16.8E",1+plan.first_physical()+j,row.iterations,row.error);
    }
    for (std::size_t row=0;row<pdf.size();++row) {
      const auto& r=pdf[row];
      line(out,"COAST PDF field=%zu pass=%zu nv=%zu iterations=%u initial=%.9E error=%.9E",
           row/width/plan.passes,1+(row/width)%plan.passes,
           plan.flow+1+width*(row/width/plan.passes)+row%width,r.iterations,r.initial,r.error);
    }
  }
  constexpr int nv[]={1,2,3,5,4};
  for (std::size_t i=0;i<flow.size();++i)
    for (int j=0;j<5;++j) {
      const auto& row=flow[i].equation[j];
      line(out,"COAST FLOW sweep=%zu nv=%d iterations=%u initial=%.9E error=%.9E",
           i+1,nv[j],row.iterations,row.initial,row.error);
    }
}

struct Totals {
  double mass, owner_mass;
  double incoming, outgoing;
  float fuel_in, fuel_out;
};

Totals totals(const Budget& b, float fuel_weight, bool acoustic) {
  using B=Budget;
  const float supplied=b.flows[B::immersed];
  return {b.sums[B::mass],b.sums[B::owner_mass],
          acoustic ? b.sums[B::face_inlet]+b.sums[B::face_fuel] : b.flows[B::inlet]+supplied,
          acoustic ? b.sums[B::outlet] : float(b.sums[B::outlet]),
          std::abs(b.flows[B::fuel_in]*fuel_weight)+supplied,
          std::abs(b.flows[B::fuel_out]*fuel_weight)};
}

void print_balance(std::ostream& out, const Budget& b, const Totals& t,
                   const CoastLogOptions& options, int step, float time,
                   double interval, double change, double owner_change) {
  using B=Budget;
  const bool valid=interval>0.;
  const double in=t.incoming, exit=t.outgoing;
  const double storage=valid ? change/interval : 0.;
  const double defect=valid ? storage-(in-exit+b.sums[B::vapor]) : 0.;
  const double scale=std::max({std::abs(storage),std::abs(in)+std::abs(exit),1.e-30});
  const double mismatch=std::abs(in-exit)/std::max(std::abs(in),1.e-30);
  double target{};
  float patch_total{};
  bool known=false;
  for (const auto& patch:options.patches)
    if (patch.kind=="inlet") {
      target+=std::max(patch.target,0.f);
      patch_total+=std::max(patch.target,0.f);
      known=true;
    }
  if (options.inlet_target) {
    target=*options.inlet_target;
    if (!known) patch_total=float(target);
    known=true;
  }
  if (known) line(out,"COAST INLET FLOW actual_g_s=%14.6E target_g_s=%14.6E",
                  1000.f*float(t.incoming),1000.f*patch_total);
  char target_text[48]="unavailable";
  if (known) std::snprintf(target_text,sizeof target_text,"%20.12E",target);
  line(out,"COAST DOMAIN MASS BALANCE step=%d mass=%20.12E dmass_dt=%20.12E"
       " mdot_in=%20.12E mdot_in_target=%s mdot_out=%20.12E residual=%20.12E"
       " relative_residual=%20.12E inlet_outlet_mismatch=%20.12E storage_valid=%d",
       step,t.mass,storage,in,target_text,exit,defect,std::abs(defect)/scale,mismatch,int(valid));

  const double solid=b.sums[B::net]-b.sums[B::fluid], source=b.flows[B::immersed];
  const double source_error=-solid-source;
  line(out,"COAST IBM OWNER MASS LEDGER step=%d time=%20.12E owner_cells=%d"
       " owner_mass=%20.12E owner_dmass_dt=%20.12E net_face_out=%20.12E"
       " fluid_face_out=%20.12E solid_face_out=%20.12E configured_source=%20.12E"
       " implied_source=%20.12E source_residual=%20.12E source_relative_residual=%20.12E"
       " storage_valid=%d",step,time,b.owners,t.owner_mass,
       valid ? owner_change/interval : 0.,
       b.sums[B::net],b.sums[B::fluid],solid,source,-solid,source_error,
       std::abs(source_error)/std::max(std::abs(source),1.e-30),int(valid));
  line(out,"COAST CONTINUITY step=%d signed_kg_s=%20.12E absolute_kg_s=%20.12E",
       step,b.sums[B::signed_rate],b.sums[B::absolute_rate]);
}

void print_fluxes(std::ostream& out, const CoastLogOptions& options, const Totals& t) {
  out<<std::string(88,'-')<<"\n Fluxes and solver checks\n";
  line(out," floin[g/s] %10.4f  flout[g/s] %10.4f",1000.f*float(t.incoming),1000.f*float(t.outgoing));
  line(out," fuin[g/s] %10.4f  fuout[g/s] %10.4f",1000.f*t.fuel_in,1000.f*t.fuel_out);
  if (options.patches.empty()) return;
  const auto exits=std::count_if(options.patches.begin(),options.patches.end(),
                                [](const auto& p){return p.kind=="outlet";});
  out<<" Patch boundary mass flow[g/s]\n";
  for (const auto& p:options.patches) {
    if (p.kind!="inlet" && !(p.kind=="outlet" && exits==1)) continue;
    const float value=p.kind=="inlet" ? p.target : float(t.outgoing);
    line(out," patch_flow[g/s] %8s %24s %10.4f",p.kind.c_str(),p.name.c_str(),
         1000.f*std::max(value,0.f));
  }
}

void print_saved(std::ostream& out, int step, CoastSaving saving) {
  if (saving.restart_written) out<<"  --- Present solution saved ---\n";
  else if (saving.finished) out<<"  --- Present solution not saved ---\n";
  if (saving.visit_written) {
    out<<" ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n"
          "         SAVING VTK SOLUTION\n"
          " ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n";
    line(out," initial_step=%12d",saving.initial_step);
    line(out," istep=%12d",step);
    line(out," stepsave=%12d",saving.stepsave);
    out<<"  --- vtk files saved ---\n";
  }
  if (saving.finished) out<<"  --- finished ---\n";
}

void print_cpu(std::ostream& out, const CoastCpu& cost) {
  out<<" CPU avg cost[s]\n";
  line(out," momentum %8.3f  continuity %8.3f  bc/update %8.3f",
       cost.momentum.mean(),cost.continuity.mean(),cost.boundary.mean());
  line(out," statistics %8.3f  tpdf_scalar %8.3f  weiner_mix %8.3f",
       cost.statistics.mean(),cost.scalar.mean(),cost.mixing.mean());
  line(out," reactor %8.3f  spray %8.3f  tpdf_total %8.3f",
       cost.reactor.mean(),cost.spray.mean(),cost.pdf.mean());
}

void print_timing(std::ostream& out, const CoastCpu& cost, int step, float time,
                  float dt, float pressure, float cfl,const device::Times* t,double wall) {
  const double stages=cost.momentum.mean()+cost.continuity.mean()+cost.boundary.mean()+
      cost.statistics.mean()+cost.scalar.mean()+cost.mixing.mean()+cost.reactor.mean()+
      cost.spray.mean();
  const double total=std::max(cost.flow.mean()+cost.pdf.mean(),stages);
  double cols[]={time,dt,total,cost.momentum.mean(),cost.continuity.mean(),
    cost.boundary.mean(),cost.statistics.mean(),cost.scalar.mean(),cost.mixing.mean(),
    cost.reactor.mean(),cost.pdf.mean(),cost.spray.mean(),pressure,cfl};
  if(t) {
    using S=device::Stage;
    cols[2]=wall;
    cols[3]=(*t)[S::momentum]; cols[4]=t->projection();
    cols[5]=(*t)[S::boundary]; cols[6]=(*t)[S::observe];
    cols[7]=(*t)[S::transport]; cols[8]=(*t)[S::mix];
    cols[9]=(*t)[S::react]+(*t)[S::thermal];
    cols[10]=cols[7]+cols[8]+cols[9];
  }
  char text[64];
  std::snprintf(text,sizeof text,"%10d ",step);
  out<<text;
  for (double v:cols) {
    if (!std::isfinite(v)) throw std::runtime_error("invalid timing record");
    std::snprintf(text,sizeof text,"%14.6E",v);
    out<<text;
  }
  out<<'\n';
}

} // namespace

bool CoastScreen::open(CoastBlock& a, const CoastLogOptions& options, int initial) {
  bool ok=MPI_Comm_size(a.comm,&ranks_)==MPI_SUCCESS;
  double inventory[2]{};
  try {
    options_=options;
    if (a.acoustic || a.shared) {
      // Use the density actually advanced by this pressure equation.
      const auto* inventory_rho=a.acoustic ? a.arrays.at("acoustic_mass").get<double>(a.n) : nullptr;
      const auto* rho=a.f("rho");
      const auto* vol=a.f("ajc"), *mask=a.f("imbflag_real");
      const auto* owner=a.i("inlet");
      a.each([&](int p,int,int,int) {
        if (mask[p]!=1.f) return;
        const double mass=(inventory_rho ? inventory_rho[p] : double(rho[p]))*std::abs(vol[p]);
        if (!(mass>0. && std::isfinite(mass))) ok=false;
        inventory[0]+=mass;
        if (owner[p]) inventory[1]+=mass;
      });
    }
    for (auto name:{"cou","diffnum"}) {
      if (a.has(name)) a.arrays.at(name).get<float>(3);
      else a.arrays[name].allocate<float>(3);
    }
    if (!a.rank) {
      const auto& root=options.root;
      if (root.empty()) throw std::runtime_error("missing output root");
      extrema_.resize(std::size_t(ranks_)*(locations+2));
      if (options.debug_info) directory(root,options.info_dir);
      if (options.screen_enabled) {
        const auto& file=options.screen_file;
        if (file.empty() || file.has_parent_path() || file=="." || file==".." ||
            file.extension()==".d" || file.extension()==".json" || file=="timing.dat")
          throw std::runtime_error("invalid screen_file");
        append_log(screen_,directory(root,options.log_dir)/file,initial,false);
        if (a.acoustic)
          screen_<<"COAST ACOUSTIC pressure=absolute_kPa visit_pressure=absolute_Pa "
                    "inventory=harmonic_density boundary=accepted_flux\n";
      }
      if (options.performance_monitor) {
        append_log(timing_,directory(root,"monitor")/"timing.dat",initial,true);
        if (options.resident)
          timing_<<"# step time dt total_wall momentum pressure boundary\n"
                   "# observation tpdf_scalar tpdf_mix reactor_and_thermal tpdf spray p_res cfl\n";
        else timing_<<"# step time dt total_cpu momentum continuity boundary\n"
                 "# statistics tpdf_scalar tpdf_mix reactor tpdf spray p_res cfl\n";
        timing_.flush();
        ok=ok && timing_.good();
      }
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr,"COAST log initialization rank=%d: %s\n",a.rank,e.what());
    ok=false;
  }
  if (!a.minimum(ok ? 1.f : 0.f)) return false;
  if (a.acoustic || a.shared) {
    double total[2]{};
    if (MPI_Reduce(inventory,total,2,MPI_DOUBLE,MPI_SUM,0,a.comm)!=MPI_SUCCESS) return false;
    mass_=total[0];
    owner_mass_=total[1];
    previous_=initial;
  }
  if (options.debug_info) {
    try {
      const auto path=options.root/options.info_dir/("info."+std::to_string(1000+a.rank).substr(1));
      if (fs::is_symlink(path)) throw std::runtime_error("invalid information file");
      std::ofstream info(path,std::ios::app);
      char host[MPI_MAX_PROCESSOR_NAME]{};
      int length{};
      MPI_Get_processor_name(host,&length);
      if (a.liquid || a.shared) {
        const auto fuel=a.shared ? a.shared->fuel : a.pdf.inverse.at(6);
        info<<" jfuel= "<<fuel+1<<' '<<a.pdf.names.at(fuel);
      } else if (a.has("inlet_blend"))
        info<<(a.f("inlet_blend")[JlSpecies::ch4]>0.f ? " jfuel= 1 CH4 6 H2" : " jfuel= 6 H2");
      else info<<" jfuel= 1 CH4";
      info<<"\n  --- Output for domain number : MYDOM = "<<a.rank
          <<"\n                               : RANK  = "<<a.rank
          <<"\n                               : HOST  = "<<std::string(host,length)
          <<"\n nseed= 8 seed=";
      for (int seed:options.seed) info<<' '<<seed;
      info<<"\n restart step="<<initial<<" nx="<<a.nx<<" ny="<<a.ny<<" nz="<<a.nz<<'\n';
      info.close();
      ok=info.good();
    } catch (...) { ok=false; }
    if (!a.minimum(ok ? 1.f : 0.f)) return false;
  }
  start_=last_=MPI_Wtime();
  return true;
}

void CoastScreen::capture_inlet(CoastBlock& a) {
  const auto g=flow_grid(a);
  const auto* owner=a.i("inlet");
  const auto* density=a.f("rho");
  const auto* f=a.f("f");
  inlet_=0.f;
  const auto* supplied=a.fuel_patch.empty() ? nullptr : a.f("start_gj");
  a.each([&](int p,int,int,int) {
    if (!owner[p]) return;
    if (supplied) {
      if (!g.flag[p-a.sy]) inlet_+=supplied[p];
      return;
    }
    // The supported IBM fuel patch is normal to +y.
    const float width=.5f*g.spacing(p-1,2);
    const float depth=.5f*g.spacing(p-a.sz,2*a.sz);
    const float u=f[p],v=f[p+a.n],w=f[p+2*a.n];
    inlet_+=std::max(density[p],0.f)*std::sqrt(u*u+v*v+w*w)*(width*depth);
  });
  captured_=true;
}

void CoastScreen::capture_device(const device::Observation& observation,
                                 const device::Times& times,double seconds) {
  observed_=&observation;
  times_=&times;
  seconds_=seconds;
  captured_=true;
}

bool CoastScreen::write(CoastBlock& a, int step, float time, float dt_before,
                        const std::vector<FlowSweep>& flow, const std::vector<PdfResult>& pdf,
                        CoastSaving saving) {
  bool ok=captured_ && step>previous_ && dt_before>0 && a.dt>0 &&
          std::isfinite(time) && !flow.empty();
  captured_=false;
  Budget local, global;
  try {
    if(options_.resident) {
      if(!observed_ || !times_ || !(seconds_>0.) || step-previous_!=1)
        throw std::runtime_error("missing resident step summary");
      std::copy_n(observed_->sums,Budget::nq,local.sums.begin());
      std::copy_n(observed_->flows,Budget::nf,local.flows.begin());
      std::copy_n(observed_->sample,locations+2,local.sample.begin());
      local.owners=observed_->owners;
      local.valid=!observed_->bad;
    } else local=sample(a,inlet_);
    ok=ok && local.valid;
  } catch (const std::exception& e) {
    std::fprintf(stderr,"COAST diagnostics rank=%d: %s\n",a.rank,e.what());
    ok=false;
  }
  if (!a.minimum(ok ? 1.f : 0.f)) return false;
  double delta[2]{};
  if(options_.resident) {
    double local_change[]={observed_->change,observed_->owner_change};
    if(MPI_Reduce(local_change,delta,2,MPI_DOUBLE,MPI_SUM,0,a.comm)!=MPI_SUCCESS)return false;
  }
  const int quantities=(a.acoustic || a.liquid || a.shared) ? Budget::nq :
      (a.has("inlet_blend") ? Budget::face_inlet : Budget::fuel_loss);
  if (MPI_Reduce(local.sums.data(),global.sums.data(),quantities,MPI_DOUBLE,MPI_SUM,0,a.comm)!=MPI_SUCCESS ||
      MPI_Reduce(local.flows.data(),global.flows.data(),Budget::nf,MPI_FLOAT,MPI_SUM,0,a.comm)!=MPI_SUCCESS ||
      MPI_Reduce(&local.owners,&global.owners,1,MPI_INT,MPI_SUM,0,a.comm)!=MPI_SUCCESS ||
      MPI_Gather(local.sample.data(),locations+2,MPI_FLOAT,extrema_.data(),locations+2,
                 MPI_FLOAT,0,a.comm)!=MPI_SUCCESS) return false;

  if (!a.rank) try {
    const double now=MPI_Wtime();
    const auto& pressure=flow.back().equation[4];
    const auto* cou=a.f("cou");
    const auto* diff=a.f("diffnum");
    const float cfl=std::max({cou[0],cou[1],cou[2]});
    const bool blend=a.has("inlet_blend");
    const Totals t=totals(global,(blend || a.liquid || a.shared) ? 1.f : float(a.d("wm")[JlSpecies::ch4]),a.acoustic);
    const double interval=previous_>=0 ? double(step-previous_)*double(a.dt) : 0.;
    if (!pressure.valid || !std::isfinite(pressure.error) || !std::isfinite(cfl) ||
        (!options_.resident && (!cpu.pdf.count || !cpu.flow.count || !cpu.continuity.count ||
        !cpu.momentum.count || !cpu.boundary.count || !cpu.pressure.count)))
      throw std::runtime_error("incomplete solver diagnostics or CPU samples");
    std::ostringstream summary, timing;
    if (options_.screen_enabled) {
      print_equations(summary,a.pdf,flow,pdf);
      if (a.scheme_d) summary<<a.tcr_report;
      const double change=options_.resident ? delta[0] : t.mass-mass_;
      const double owners=options_.resident ? delta[1] : t.owner_mass-owner_mass_;
      print_balance(summary,global,t,options_,step,time,interval,change,owners);
      summary<<std::string(88,'=')<<"\n STEP SUMMARY\n"<<std::string(88,'-')
             <<"\n      istep       time[s]       dt[us]       cpu[s]\n";
      line(summary," %10d  %11.4f  %11.4f  %11.4f",step,time,a.dt*1.e6f,CoastCpu::now());
      line(summary," wall_elapsed[s] %10.2f  wall_step[s] %10.2f  wall_avg_summary[s] %10.2f",
           now-start_,now-last_,(now-start_)/(summaries_+1));
      line(summary," CFLmax %9.5f  cou_xyz %9.5f %9.5f %9.5f",cfl,cou[0],cou[1],cou[2]);
      line(summary," diff_xyz %9.5f %9.5f %9.5f  dt old/new[us] %9.4f %9.4f",
           diff[0],diff[1],diff[2],dt_before*1.e6f,a.dt*1.e6f);
      if (options_.resident)
        line(summary," CUDA resident wall_step_solver[s] %.9g pressure_stage_wall[s] %.9g linear_solves %d",
             seconds_,times_->projection(),times_->solves);
      else print_cpu(summary,cpu);
      print_load(summary,extrema_,ranks_);
      print_fluxes(summary,options_,t);
      if (a.liquid) {
        line(summary,"COAST SPRAY step=%d liquid_step=%d gas_source_kg_s=%20.12E "
             "inlet_kg_s=%20.12E outlet_kg_s=%20.12E",step,a.liquid->history.spray_step,
             global.sums[Budget::vapor],t.incoming,t.outgoing);
        line(summary,"COAST FUEL species=%s net_consumption_kg_s=%20.12E c_dot=net_kmol_kg_s",
             a.pdf.names.at(a.pdf.inverse.at(6)).c_str(),global.sums[Budget::fuel_loss]);
      } else if (a.shared)
        line(summary,"COAST FUEL species=%s net_consumption_kg_s=%20.12E c_dot=net_kmol_kg_s",
             a.pdf.names.at(a.shared->fuel).c_str(),global.sums[Budget::fuel_loss]);
      else if (blend)
        line(summary,"COAST FUEL species=%s net_consumption_kg_s=%20.12E c_dot=net_kmol_kg_s",
             a.f("inlet_blend")[JlSpecies::ch4]>0.f ? "CH4+H2" : "H2",
             global.sums[Budget::fuel_loss]);
      line(summary," heat_power[W] %12.4E  p_res(nv=4) %10.6f",
           global.flows[Budget::power],pressure.error);
      line(summary," 压力后端 %18s  iter %5u  res %10.3E",
           options_.resident ? "cuda_gmres_diag" : a.use_ij ? "hypre_ij_boomeramg" : "legacy_iccg",
           pressure.iterations,pressure.error);
      line(summary," 压力初始残差 %10.3E  pressure_time[s] %8.3f  fallback F none",
           pressure.initial/a.f("rnorm")[3],
           options_.resident ? times_->solve_mean() : cpu.pressure.mean());
      if (a.fixed_pressure()) {
        for (std::size_t i=0;i<flow.size();++i) {
          const auto& dp=flow[i].equation[4];
          if (dp.error>a.f("tol")[3])
            line(summary,"COAST PRESSURE sweep=%zu tolerance=%.9g exit_error=%.9g converged=0 restored_best=1",
                 i+1,a.f("tol")[3],dp.error);
        }
      }
      print_extrema(summary,extrema_,ranks_,!a.fixed_pressure());
      summary<<std::string(88,'=')<<'\n';
      print_saved(summary,step,saving);
    }
    if (options_.performance_monitor)
      print_timing(timing,cpu,step,time,a.dt,pressure.error,cfl,times_,seconds_);
    if (options_.screen_enabled) {
      screen_<<summary.str()<<std::flush;
      ok=screen_.good();
    }
    if (options_.performance_monitor) {
      timing_<<timing.str()<<std::flush;
      ok=ok && timing_.good();
    }
    mass_=t.mass;
    owner_mass_=t.owner_mass;
    last_=now;
    ++summaries_;
  } catch (const std::exception& e) {
    std::fprintf(stderr,"COAST log step=%d: %s\n",step,e.what());
    ok=false;
  }
  observed_=nullptr;
  times_=nullptr;
  previous_=step;
  return a.minimum(ok ? 1.f : 0.f)!=0.f;
}

} // namespace hundun::detail
