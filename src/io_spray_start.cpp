// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_coast_spray_detail.hpp"
#include "io_coast_init_detail.hpp"
#include "pdf_kerosene_detail.hpp"
#include "pdf_counter_detail.hpp"

#include <algorithm>
#include <cstdint>
#include <sstream>

namespace hundun::detail {
namespace {

// The archived spray deck has one fixed, external air stream. Use the
// native volume fractions and the same thermochemistry as the reactor.
void air(CoastBlock& a,const CoastCase& input,const CoastKerosene& gas) {
  std::ifstream file(input.boundary);
  std::string text((std::istreambuf_iterator<char>(file)),{});
  for (char& ch:text) if (ch==';' || ch=='(' || ch==')') ch=' ';
  std::istringstream words(text);
  auto expect=[&](const char* tokens) {
    std::istringstream keys(tokens);
    std::string key,value;
    while (keys>>key)
      if (!(words>>value) || value!=key) throw std::runtime_error("air boundary expected "+key);
  };
  expect("version 1 patch");
  std::string label;
  words>>label;
  expect("{ kind inlet type fixedVelocityInlet enabled true allowEmpty false priority 10 "
         "selector { source externalBoundary side south marker -1 region all } "
         "targetMarker -1 U fixedValue");
  float speed{},v{},w{},t{},p{};
  double oxygen{},nitrogen{};
  words>>speed>>v>>w;
  expect("T fixedValue"); words>>t;
  expect("p fixedValue"); words>>p;
  expect("composition volumeFraction { O2"); words>>oxygen;
  expect("N2"); words>>nitrogen;
  expect("normalize true } }");
  if (words>>label || !(speed>0 && v==0 && w==0 && t>0 && p==input.pressure &&
      nitrogen>0 && std::abs(oxygen/nitrogen-.264)<1.e-7))
    throw std::runtime_error("unsupported spray carrier boundary");
  const auto recovery=gas.recovery<4>(a.acoustic);
  if (a.acoustic && (t<recovery.minimum_temperature || t>recovery.maximum_temperature))
    throw std::runtime_error("spray inlet outside gas thermodynamic table");
  const int o2=a.pdf.inverse[4], n2=a.pdf.inverse[5];
  const double mass=oxygen*gas.weight()[o2]+nitrogen*gas.weight()[n2];
  std::array<float,8> stream{};
  stream[o2]=float(oxygen/mass);
  stream[n2]=float(nitrogen/mass);
  double enthalpy=0;
  for (int j:{o2,n2}) {
    const auto& r=recovery.table[j];
    const auto& b=t>r.split ? r.high : r.low;
    double h=double(t)*b[4]/5.;
    for (int k=4;k>0;--k) h=(b[k-1]/k+h)*t;
    enthalpy+=stream[j]*(h+b[5]);
  }
  stream[7]=float(enthalpy*recovery.gas_constant);
  const float rho=float(p/(recovery.gas_constant*t*(stream[o2]+stream[n2])));
  const int width=a.pdf.patch_width();
  const char* table[]={"fsth","fnth","fwst","fest","flft","frht"};
  const int extent[]={a.nx+4,a.ny+4,a.nz+4};
  for (int d=0;d<6;++d) {
    auto& values=a.arrays[table[d]];
    const int count=a.n/extent[d/2];
    values.allocate<float>(width*count);
    values.shape={4,2,1,width,1,count};
  }
  a.arrays["inlet"].allocate<int>(a.n); // No immersed fuel inlet.
  *a.arrays["rtime"].allocate<float>(1)=.00962f/speed;
  std::fill_n(a.f("field_temperature"),a.n*a.pdf.groups,t);
  std::fill_n(a.f("field_density"),a.n*a.pdf.groups,rho);
  const auto bc=predictor_boundary(a);
  int inlet=0,outlet=0;
  auto* f=a.f("f");
  bc.faces([&](int side,int i,int cell,int ghost,int mark) {
    if (mark==-2) outlet+=bc.fluid[cell];
    if (mark!=-1) return;
    if (side!=0) throw std::runtime_error("unexpected spray air inlet face");
    // An inlet must reach two fluid cells into the mesh. For a matched
    // patch the exterior pressure sample is a fluid ghost even when
    // the triangulated body crosses its center.
    const bool open=bc.fluid[cell] && bc.fluid[cell+1];
    auto* row=a.f("fsth")+width*i;
    if (!open) {
      // Unmatched parts of the inlet become stationary walls or are
      // handled by the immersed boundary. No inlet scalar survives.
      a.i("ibs")[i]=bc.fluid[ghost] ? -5 : -100;
      std::fill_n(row,width,0.f);
      for (int c=0;c<3;++c) f[ghost+c*a.n]=0.f;
      return;
    }
    a.i("imbflag")[ghost]=a.i("imbmark")[ghost]=1;
    a.f("imbflag_real")[ghost]=1.f;
    ++inlet;
    row[0]=speed;
    row[5]=stream[7];
    for(int j=0;j<a.pdf.groups;++j)
      std::copy_n(stream.begin(),8,row+6+j*8);
    row[width-3]=t; row[width-2]=p; row[width-1]=rho;
    for(int c=0;c<3;++c) f[c*a.n+ghost]=row[c];
  });
  if (!(a.sum(float(inlet))>0 && a.sum(float(outlet))>0))
    throw std::runtime_error("missing open carrier boundary");
}

template<class F> void local_read(CoastBlock& a,F read) {
  std::exception_ptr error;
  try { read(); } catch (...) { error=std::current_exception(); }
  if (!a.minimum(error ? 0.f : 1.f)) {
    if (error) std::rethrow_exception(error);
    throw std::runtime_error("another partition rejected the spray archive");
  }
}
}  // namespace

void open_spray_archive(CoastBlock& a,const ApplicationRunOptions& options,
                        CaseConfig& c,CoastArchive& out,SprayRun& run) {
#ifndef HUNDUN_COAST_IJ
  throw std::runtime_error("spray continuation requires the MPICH mixed-index HYPRE IJ backend");
#else
  int ranks{};
  MPI_Comm_size(a.comm,&ranks);
  auto& in=out.input;
  local_read(a,[&] {
    if (in.pressure_solver_backend!="hypre_ij_boomeramg" || in.sgs_viscosity!="smagorinsky" ||
        in.mixing!="tcr" || in.compressible || in.fields!=4 || ranks!=in.ranks ||
        !options.steps || options.initial_state ||
        options.end_time!=0 || !options.restart_source_case.empty() ||
        std::filesystem::exists(options.run_directory/"Restart"))
      throw std::runtime_error("spray requires an original restart and a fresh output directory");
    if ((options.steps>1 || !options.restart_directory.empty() || a.acoustic) &&
        (options.spray_volume_control || options.spray_prefix))
      throw std::runtime_error("spray replay options require one original low-Mach step");
    run.layout=read_coast_decomp(in.decomp);
    run.grid=read_coast_grid(in.decomp,run.layout,a.rank);
    run.gas=std::make_unique<CoastKerosene>(in.fuel,in.fields);
    run.pressure=in.pressure;
    run.seed=in.seed[0];
    run.stream.emplace(a.rank);
    run.injection=read_coast_spray_plan(in.root,ranks);
    run.injection.prefix=options.spray_prefix;
    a.pdf=run.gas->plan();
    coast_controls(a,in);
    a.use_ij=true;
    *a.f("alpha")=.5f;
    a.smagorinsky=true;
    *a.arrays["spray_schmidt"].allocate<float>(1)=2.f;
    // Imported four-field TCR starts with the unfiltered dynamic state.
    // scheme_d selects the separate persistent gas-only root procedure.
    a.scheme_d=false;
    *a.i("ibm_wall_function_enabled")=1;
    *a.arrays["cs0"].allocate<float>(1)=in.cs0;
    for (auto key:{"cou","diffnum","pec"}) a.arrays[key].allocate<float>(3);
  });
  mesh_coast_grid(a,run.layout,run.grid,in.geometry);
  local_read(a,[&] {
    std::fill_n(a.arrays["cs"].allocate<float>(a.n),a.n,in.cs0);
    allocate_coast_fields(a);
    if (options.spray_volume_control)
      a.arrays["spray_odd"].allocate<float>(std::size_t(a.n)*a.pdf.components*a.pdf.fields);
    out.layout={run.grid.owned,in.fields,a.pdf.names};
    out.visit=read_coast_visit(in.vtk,out.layout.species,false,run.gas->vapor(),in.turbstat,a.acoustic,in.turbread);
    a.arrays["tcr_view"].allocate<float>(5*a.n);
    const auto clock=read_coast_restart(coast_restart_files(in.restart,a.rank),out.layout,
                            a.f("f"),a.pdf.state_width()*a.n,a.f("p"),a.n);
    run.state=read_coast_spray(in.restart,a.rank,out.layout,clock);
    if (options.steps>std::uint64_t(INT32_MAX-std::max(clock.step,run.state.history.spray_step)))
      throw std::runtime_error("spray window exceeds the gas or parcel clock");
    CoastSprayMap checked;
    map_coast_spray(out.layout,*run.gas,run.injection,run.state,checked);
    a.liquid=&run.state;
    *a.i("istep")=c.step=out.initial=clock.step;
    *a.i("niter")=c.sweeps=in.itnum;
    *a.f("dtim")=a.dt=clock.dt_s;
    c.time=clock.time_s;
  });
  air(a,in,*run.gas);
  if (out.ports.enabled) local_read(a,[&] { out.ports.bind(a,nullptr); });
  if (!prepare_coast_scalars(a)) throw std::runtime_error("spray scalar boundary");
  if (!recover_kerosene(a,*run.gas,in.pressure)) throw std::runtime_error("spray EOS recovery");
  a.prepare(in.root);
  if (!viscosity_kerosene(a,*run.gas)) throw std::runtime_error("spray viscosity");
  // Restore the prescribed state after rebuilding the material arrays.
  const auto patch=predictor_boundary(a);
  patch.faces([&](int face,int i,int p,int q,int mark) {
    if (mark!=-1 || !patch.fluid[p]) return;
    const float* row=patch.data[face]+i*patch.fields;
    a.f("rho")[q]=row[patch.fields-1];
    a.f("temp")[q]=row[patch.fields-3];
  });
  init_coast_flux(a,{});
  // Build the cold deck first. A native state then replaces all dynamic
  // arrays, including projected fluxes. Never reconstruct them afterwards.
  const bool resume=!options.restart_directory.empty();
  const bool save=options.restart_interval && !options.spray_prefix && !options.spray_volume_control;
  if (resume || save)
    local_read(a,[&] { run.history(a,options,out,c); });
  if (!a.rank) std::printf("SPRAY experimental=1 scope=%s pressure_loss=unverified\n",
      options.steps==1 ? "single_step" : "continuous");
  if (!a.rank)
    std::printf("SPRAY continuation=rank_stream tcr=species_matrix_after_startup native=%d legacy_final=%d restore=%s\n",
                int(save),int(!a.acoustic),resume ? "native" : "fortran");
  if (!a.rank) std::printf("SPRAY input=%s step=%d liquid_step=%d pressure_Pa=%.9g Cs=%.8g "
                           "tcr=dynamic_cdphyso cold_root=%d seed=%d parcels=%s mach_drag=off "
                           "reactor=kerosene_4_step dvode_mf=22 temperature_K=[600,3200)\n",
                           in.input.string().c_str(),c.step,run.state.history.spray_step,
                           run.pressure,in.cs0,int(!resume),run.seed,resume ? "restored" : "rank_seeded");
#endif
}

void SprayRun::noise(CoastBlock& a) const {
  auto* x=a.f("xrand");
  for (int pair=1;pair<=a.pdf.fields/2;++pair)
    for (int d=1;d<=3;++d) {
      const int j=(d-1)*a.pdf.fields+2*(pair-1);
      x[j]=counter_sign(seed,*a.i("istep"),pair,d);
      x[j+1]=-x[j];
    }
}

}  // namespace hundun::detail
#endif
