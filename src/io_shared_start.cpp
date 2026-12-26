// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_archive_detail.hpp"
#include "bc_coast_detail.hpp"
#include "data_initial_detail.hpp"
#include <numeric>
#include "io_coast_grid_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "pdf_shared_detail.hpp"

#include <cstdlib>
#include <filesystem>

namespace hundun::detail {
namespace {
namespace fs=std::filesystem;
void tables(CoastBlock& a,CoastCase& input,SharedMix& mix) {
  // External code is an explicit process-level choice. An input file
  // alone cannot instruct the solver to load a dynamic library.
  const auto* path=std::getenv("HUNDUN_RATE_LIBRARY");
  const auto* hash=std::getenv("HUNDUN_RATE_SHA256");
  if ((path!=nullptr)!=(hash!=nullptr) ||
      (path && (!*path || !*hash || fs::exists(input.fuel/"linkfile.d"))))
    throw std::runtime_error("external rates require an absolute library and matching digest without linkfile.d");
  mix.control=input.shared;
  mix.dynamic_stress=input.sgs_viscosity=="dyn_stress_lilly";
  mix.phase.open(input.fuel,input.mechanism,path ? path : "",hash ? hash : "");
  const auto& id=mix.phase.identity();
  input.species=id.species_names;
  a.pdf.bind(input.species,input.fields);
  a.shared=&mix;
  a.variable_gas=true;
  coast_controls(a,input);
  const auto& w=id.molecular_weights_kg_per_kmol;
  auto* mass=a.arrays["wm"].allocate<double>(w.size());
  auto* formation=a.arrays["enth_fg"].allocate<double>(w.size());
  for (int k=0;k<a.pdf.species;++k) {
    mass[k]=w[k];
    formation[k]=mix.phase.molar_h(k,298.15);
  }
  *a.arrays["inlet_pressure"].allocate<float>(1)=input.pressure;
  const int o=mix.phase.index("O2"),n=mix.phase.index("N2");
  std::vector<double> y(w.size());
  y[o]=w[o]/(w[o]+w[n]/.264f);
  y[n]=1.-y[o];
  GasPoint air;
  if (!mix.phase.pt(input.pressure,mix.bluff() ? 298.15 : 295.,y.data(),air))
    throw std::runtime_error("LES reference state");
  const double cv=air.cp-input.pressure/(air.rho*air.t);
  if (!(cv>0.)) throw std::runtime_error("LES air heat capacity");
  *a.arrays["rtime"].allocate<float>(1)=float(.00962/
      (std::sqrt(air.cp/cv*input.pressure/air.rho)+(mix.bluff() ? 18.3 : 9.2554)));
}

void state(CoastBlock& a,const ApplicationRunOptions& options,CoastArchive& out,CaseConfig& c) {
  const auto& input=out.input;
  c.identity=coast_case_id(a,input);
  if (options.restart_directory.empty()) {
    allocate_coast_fields(a);
    if (input.read_restart) {
      const auto clock=read_coast_restart(coast_restart_files(input.restart,a.rank),out.layout,
                                         a.f("f"),a.pdf.state_width()*a.n,a.f("p"),a.n);
      if (clock.dt_s!=input.shared.dt || clock.step<input.shared.first)
        throw std::runtime_error("incorrect LES archive time level");
      c.step=*a.i("istep")=clock.step;
      *a.f("dtim")=clock.dt_s;
      *a.i("niter")=c.sweeps;
      c.time=clock.time_s;
      a.prepare(input.root);
      import_shared(a,out,c);
    } else {
      c.step=*a.i("istep")=0;
      *a.f("dtim")=input.shared.dt;
      *a.i("niter")=c.sweeps;
      c.time=0.;
      start_shared_history(a);
      a.prepare(input.root);
      start_shared_fields(a,input);
    }
  } else {
    if (c.identity!=c.expected_case) throw std::runtime_error("LES controls or grid changed");
    auto root=options.restart_directory;
    if (fs::is_regular_file(root)) root=root.parent_path();
    a.load(root/("state"+std::to_string(c.step)+a.suffix()),true);
    if (coast_state_id(a)!=c.expected_state || *a.f("gas_time")!=c.time)
      throw std::runtime_error("invalid native LES state");
    a.prepare(input.root);
  }
  if (options.steps>std::uint64_t(INT32_MAX-c.step))
    throw std::runtime_error("invalid LES run interval");
  check_shared(a,c.step);
  a.arrays["tcr_view"].allocate<float>(3*a.n);
  a.arrays["tcr_kappa"].allocate<float>(a.n);
  out.visit=shared_visit(a.pdf.names);
}

}  // namespace

void open_shared(CoastBlock& a,const ApplicationRunOptions& options,CaseConfig& c,ReactingModel& model,
                 CoastArchive& out,SharedMix& mix,PdfGas& gas) {
  auto& input=out.input;
  CoastDecomp layout;
  CoastGrid grid;
  int ranks{};
  MPI_Comm_size(a.comm,&ranks);
  std::exception_ptr error;
  try {
    if (input.ranks!=ranks || options.initial_state ||
        options.end_time!=0 || !options.restart_source_case.empty())
      throw std::runtime_error("incompatible shared LES partition, initialization or stop time");
    tables(a,input,mix);
    c.sweeps=input.itnum;
    if (!options.restart_directory.empty()) read_coast_manifest(a,options.restart_directory,c);
    layout=read_coast_decomp(input.decomp);
    grid=read_coast_grid(input.decomp,layout,a.rank);
    if (int(layout.owned.size())!=ranks) throw std::runtime_error("LES decomposition");
  } catch (...) {error=std::current_exception();}
  if (!a.minimum(error ? 0.f : 1.f)) {
    if (error) std::rethrow_exception(error);
    throw std::runtime_error("LES input rejected by another partition");
  }
  mesh_coast_grid(a,layout,grid,{});
  out.layout={grid.owned,input.fields,a.pdf.names};
  a.arrays["inlet"].allocate<int>(a.n);
  try {
    shared_boundary(a,out);
    state(a,options,out,c);
    mix.bind(a);
  } catch (...) {error=std::current_exception();}
  if (!a.minimum(error ? 0.f : 1.f)) {
    if (error) std::rethrow_exception(error);
    throw std::runtime_error("LES initial state rejected by another partition");
  }
  const bool from_profile=!input.read_restart && options.restart_directory.empty();
  if (from_profile) {
    GasInitial fields{a};
    fields.halos();
    auto* sum=a.f("sumn");
    for (int p=0;p<a.n;++p) {
      const auto* mean=fields.mean+p*fields.nc;
      sum[p]=std::accumulate(mean,mean+fields.ns,0.f);
      fields.f[4*a.n+p]=float(std::inner_product(
          mix.bilger.begin(),mix.bilger.end(),mean,mix.air));
    }
    const auto bc=predictor_boundary(a);
    bc.faces([&](int,int,int p,int q,int marker) {
      if (marker==-1 || marker==-100) return;
      for (int j=0;j<3;++j) fields.f[q+j*a.n]=fields.f[p+j*a.n];
    });
    init_coast_flux(a,{});
    for (auto key:{"fold","fbar"})
      std::copy_n(fields.f,(a.pdf.flow+a.pdf.scalars)*a.n,a.f(key));
    std::copy_n(fields.pressure,a.n,a.f("pold"));
    std::copy_n(fields.rho,a.n,a.f("rhold"));
  }
  gas.bind(a,from_profile);
  model.gas=&gas;
  model.compressible=true;
  model.scheme_d=true; // mix once after transport, without a second implicit IEM source
  model.mixing=comb::Iem{input.cd}.transport(comb::PdfMath::vector);
  model.reactor.dt=a.dt;
  model.reference_pressure=input.pressure;
  model.epsilon=*a.f("uround");
  if (!a.rank) std::printf("LES archive=%s kind=%d base=%d previous_root=%d preview=%s active=%s "
      "dt_s=%.12g seed=%d refine=%d sgs=%s pressure=%s mechanism=%s sha256=%s "
      "fuel=%s rates=%s reactions=%zu integration=dvode\n",
      options.restart_directory.empty() ? (input.read_restart ? "original":"initial") : "native",int(input.shared.kind),c.step,
      *a.i("last_mix"),input.mixing.c_str(),input.shared.tcr ? "tcr" : "iem",
      input.shared.dt,input.shared.seed,input.shared.refine,input.sgs_viscosity.c_str(),
      input.pressure_solver_backend.c_str(),input.mechanism.c_str(),
      mix.phase.identity().mechanism_sha256.c_str(),a.pdf.names.at(mix.fuel).c_str(),
      mix.phase.reduced() ? "external" : "linkfile",mix.phase.reactions());
}
}  // namespace hundun::detail
