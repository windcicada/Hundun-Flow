// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"
#include "bc_coast_detail.hpp"
#include "chem_coast_detail.hpp"
#include "io_coast_init_detail.hpp"
#include "io_coast_mesh_detail.hpp"
#include <cmath>
#include <cstdio>
#include <limits>

namespace hundun::detail {
namespace {
template<class Fn>
void local(CoastBlock& a, Fn fn) {
  std::exception_ptr failure;
  try { fn(); } catch (...) { failure=std::current_exception(); }
  if (!a.minimum(failure ? 0.f : 1.f)) {
    if (failure) std::rethrow_exception(failure);
    throw std::runtime_error("archive rejected on another rank");
  }
}

void controls(CoastBlock& a,const CoastCase& input) {
  a.blocks_x=input.blocks_x;
  a.blocks_z=input.blocks_z;
  auto scalar=[&](const char* name,auto value) {
    *a.arrays[name].allocate<decltype(value)>(1)=value;
  };
  scalar("small",1.e-30f);
  scalar("uround",std::numeric_limits<float>::epsilon());
  scalar("pdf_mix_cd_value",input.cd);
  scalar("alpha",0.f);
  for (auto key:{"f_c1","f_h1","f_o2"}) scalar(key,.1f);
  scalar("bilger_format",1);
  scalar("cflmin",input.cflmin);
  scalar("cflmax",input.cflmax);
  scalar("cfl_ok",input.cfl_ok);
  scalar("ibm_wall_damping_target_cfl",input.wall_target_cfl);
  scalar("ibm_wall_damping_max_multiplier",input.wall_max_multiplier);
  scalar("ibm_wall_damping_enabled",int(input.wall_damping));
  for (auto key:{"ibm_wall_function_enabled","ibm_sharp_wall_gc2","ibm_sharp_wall_g1"})
    scalar(key,0);
  auto* tvd=a.arrays["tvd"].allocate<int>(49);
  std::fill(tvd+3,tvd+49,1);
  auto* cap=a.arrays["icycl"].allocate<int>(46);
  auto* tolerance=a.arrays["tol"].allocate<float>(46);
  a.arrays["rnorm"].allocate<float>(46);
  for (int i=0;i<46;++i) {
    cap[i]=input.cycles(i);
    tolerance[i]=input.tolerance(i);
  }
  a.small=*a.f("small");
}

// These records are the native continuation state. Workspaces, linear
// factors and the inlet mask are reconstructed from the block on restart.
void allocate_state(CoastBlock& a) {
  auto field=[&](const char* name,int count) {
    a.arrays[name].allocate<float>(count);
    a.saved.emplace_back(name);
  };
  for (auto key:{"istep","niter"}) {
    a.arrays[key].allocate<int>(1);
    a.saved.emplace_back(key);
  }
  field("dtim",1);
  field("f",47*a.n);
  field("fsc",8*a.n);
  field("fstat",10*a.n);
  for (auto key:{"rho","p","temp","dpdt","drhodt","drhodp","gi","gj","gk","q","eps"})
    field(key,a.n);
  for (auto key:{"field_density","field_temperature","field_hdot"}) field(key,5*a.n);
  a.arrays["rdot"].allocate<double>(8*a.n);
  a.saved.emplace_back("rdot");
  field("xrand",12);
  if (!a.rank) {
    a.arrays["random"].allocate<int>(8);
    a.saved.emplace_back("random");
  }
}
}  // namespace

void open_coast_archive(CoastBlock& a,const ApplicationRunOptions& options,
                        CaseConfig& c,ReactingModel& model,CoastArchive& out) {
  auto& input=out.input;
  const bool resume=!options.restart_directory.empty();
  int ranks=0;
  MPI_Comm_size(a.comm,&ranks);
  local(a,[&] {
    input=read_coast_input(options.case_root);
    if (input.ranks!=ranks || input.fields!=4 || random_seed_length()!=8 ||
        options.initial_state || options.end_time!=0 || !options.restart_source_case.empty())
      throw std::runtime_error("unsupported partition, clock or random fields");
    controls(a,input);
    if (!read_coast_chemistry(a,model,input.fuel,input.pressure))
      throw std::runtime_error("mechanism initialization");
    c.sweeps=input.itnum;
    if (resume) read_coast_manifest(a,options.restart_directory,c);
  });
  const auto mesh=read_coast_mesh(a,input.runtime,input.decomp,input.restart);
  const auto bc=read_coast_boundary(a,mesh,input.boundary,model,input.cs0);
  local(a,[&] {
    out.layout={{a.nx,a.ny,a.nz},input.fields,{"CH4","O2","CO2","CO","H2O","H2","N2"}};
    out.visit=read_coast_visit(input.vtk,out.layout.species);
    if (resume) {
      auto root=options.restart_directory;
      if (std::filesystem::is_regular_file(root)) root=root.parent_path();
      a.load(root/("state"+std::to_string(c.step)+a.suffix()),true);
      if (*a.i("istep")!=c.step || *a.i("niter")!=c.sweeps)
        throw std::runtime_error("native archive clock");
    } else {
      allocate_state(a);
      const auto clock=read_coast_restart(coast_restart_files(input.restart,a.rank),out.layout,
                                         a.f("f"),47*a.n,a.f("p"),a.n);
      *a.i("istep")=c.step=clock.step;
      *a.i("niter")=c.sweeps;
      *a.f("dtim")=clock.dt_s;
      c.time=clock.time_s;
      seed_coast_thermal(a,bc);
      if (!a.rank) seed_pdf(a,input.seed);
    }
    if (c.step<0 || options.steps>std::uint64_t(INT32_MAX-c.step) || !(c.time>=0))
      throw std::runtime_error("invalid run interval");
    a.prepare(input.root);
    model.reactor.dt=a.dt;
    out.initial=c.step;
    out.log.root=options.run_directory;
    out.log.log_dir=input.log_dir;
    out.log.info_dir=input.info_dir;
    out.log.screen_file=input.screen_file;
    out.log.performance_monitor=input.performance_monitor;
    out.log.debug_info=input.debug_mode && input.rank_info;
    out.log.inlet_target=double(bc.air_rate)+bc.fuel_rate;
  });
  if (!resume) {
    if (!prepare_coast_scalars(a) || !recover_coast_chemistry(a,model))
      throw std::runtime_error("initial PDF ghost closure or thermal recovery");
    init_coast_flux(a,bc);
  }
  if (!a.rank)
    std::printf("ARCHIVE format=%s restore=%s grid=%dx%dx%d air=%d fuel=%d outlet=%d "
                "fuel_speed=%.9g reference_s=%.9g cd=%.9g itnum=%d steps=%llu "
                "restart=%d/%d save=%d plot=%d mach_clip=off\n",
                input.json ? "json":"d",resume ? "native":"fortran",
                mesh.global[0],mesh.global[1],mesh.global[2],bc.air_faces,bc.fuel_cells,bc.outlet_faces,
                bc.fuel_speed,*a.f("rtime"),input.cd,c.sweeps,
                static_cast<unsigned long long>(options.steps),input.write_restart,input.write_pdf,
                input.stepsave,input.stepplot);
}
}  // namespace hundun::detail
#endif
