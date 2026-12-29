// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"
#include "app_coast_spray_detail.hpp"
#include "pdf_tcr_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "bc_coast_detail.hpp"
#include "chem_coast_detail.hpp"
#include "io_coast_init_detail.hpp"
#include "io_coast_mesh_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace hundun::detail {
namespace {
// A native continuation uses the same ABI and partition. Fingerprints cover
// labeled typed arrays and their extents, never object padding or addresses.
struct Signature {
  std::uint64_t value=14695981039346656037ULL;
  void bytes(const void* data,std::size_t size) {
    const auto* p=static_cast<const unsigned char*>(data);
    for (std::size_t j=0;j<size;++j) value=(value^p[j])*1099511628211ULL;
  }
  void text(const std::string& x) { bytes(x.c_str(),x.size()+1); }
  void record(const CoastBlock& a,const std::string& key) {
    const auto& field=a.arrays.at(key);
    text(key);
    bytes(field.shape.data(),sizeof(field.shape));
    std::visit([&](const auto& data) { bytes(data.data(),data.size()*sizeof(data[0])); },field.values);
  }
};

std::uint64_t block_id(const CoastBlock& a,const CoastCase& input) {
  Signature id;
  id.bytes(&a.rank,sizeof(a.rank));
  if (!input.read_restart && !a.shared) id.text(input.parameters);
  if (a.acoustic) {
    // A saved pressure perturbation has meaning only with the same P0.
    id.text(a.restart_kind());
    id.bytes(&input.pressure,sizeof(input.pressure));
    if (a.aligned_gas()) id.bytes(&a.feed_rate,sizeof(a.feed_rate));
  }
  if (a.use_ij) id.text("pressure.hypre_ij_boomeramg");
  for (const auto& field:a.arrays) id.record(a,field.first);
  if (a.pdf.reordered) {
    id.text("transport.species");
    for (const auto& name:a.pdf.names) id.text(name);
  }
  if (a.shared) {
    const auto& mix=*a.shared;
    const auto& fingerprint=mix.phase.identity().composition_fingerprint;
    id.text(a.restart_kind());
    id.bytes(&fingerprint,sizeof(fingerprint));
    id.text(input.parameters);
    std::ifstream layout(input.decomp/"config",std::ios::binary);
    if (!layout) throw std::runtime_error("missing block layout");
    id.text(std::string(std::istreambuf_iterator<char>(layout),{}));
    return id.value ? id.value : 1;
  }
  for (auto file:{"chemistry.d","linkfile.d","therm.d"}) {
    std::ifstream source(input.fuel/file,std::ios::binary);
    if (!source) throw std::runtime_error("cannot identify mechanism");
    id.text(std::string(std::istreambuf_iterator<char>(source),{}));
  }
  return id.value ? id.value : 1;
}

template<class Fn>
void local(CoastBlock& a, Fn fn) {
  std::exception_ptr failure;
  try { fn(); } catch (...) { failure=std::current_exception(); }
  if (!a.minimum(failure ? 0.f : 1.f)) {
    if (failure) std::rethrow_exception(failure);
    throw std::runtime_error("archive rejected on another rank");
  }
}

}  // namespace

std::uint64_t coast_case_id(const CoastBlock& a,const CoastCase& input) {
  return block_id(a,input);
}

void coast_controls(CoastBlock& a,const CoastCase& input) {
  a.blocks_x=input.blocks_x;
  a.blocks_z=input.blocks_z;
  auto scalar=[&](const char* name,auto value) {
    *a.arrays[name].allocate<decltype(value)>(1)=value;
  };
  scalar("small",1.e-30f);
  scalar("uround",std::numeric_limits<float>::epsilon());
  a.archive_absolute=input.compressible;
  a.use_ij=input.pressure_solver_backend=="hypre_ij_boomeramg";
  a.scheme_d=input.mixing=="tcr";
  if (a.scheme_d) {
    scalar("pdf_mix_model",1);
    scalar("tcr_scale",input.tcr_scale);
    scalar("tcr_da",input.tcr_da);
    scalar("tcr_weak",input.tcr_weak);
  }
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
  const int width=a.pdf.flow+a.pdf.scalars;
  auto* tvd=a.arrays["tvd"].allocate<int>(a.pdf.patch_width());
  std::fill(tvd+3,tvd+a.pdf.patch_width(),1);
  auto* cap=a.arrays["icycl"].allocate<int>(width);
  auto* tolerance=a.arrays["tol"].allocate<float>(width);
  a.arrays["rnorm"].allocate<float>(width);
  for (int i=0;i<width;++i) {
    cap[i]=input.cycles(i);
    tolerance[i]=input.tolerance(i);
  }
  a.small=*a.f("small");
}

// These records are the native continuation state. Workspaces, linear
// factors and the inlet mask are reconstructed from the block on restart.
void allocate_coast_fields(CoastBlock& a) {
  auto field=[&](const char* name,int count) {
    a.arrays[name].allocate<float>(count);
    a.saved.emplace_back(name);
  };
  for (auto key:{"istep","niter"}) {
    a.arrays[key].allocate<int>(1);
    a.saved.emplace_back(key);
  }
  field("dtim",1);
  field("f",a.pdf.state_width()*a.n);
  field("fsc",a.pdf.components*a.n);
  field("fstat",10*a.n);
  for (auto key:{"rho","p","temp","dpdt","drhodt","drhodp","gi","gj","gk","q","eps"})
    field(key,a.n);
  for (auto key:{"field_density","field_temperature","field_hdot"}) field(key,a.pdf.groups*a.n);
  a.arrays["rdot"].allocate<double>(a.pdf.components*a.n);
  a.saved.emplace_back("rdot");
  field("xrand",3*a.pdf.fields);
  if (!a.rank) {
    a.arrays["random"].allocate<int>(8);
    a.saved.emplace_back("random");
  }
}

std::uint64_t coast_state_id(const CoastBlock& a) {
  Signature id;
  for (const auto& key:a.saved) id.record(a,key);
  return id.value;
}

void trace_coast_start(CoastBlock& a,const CoastCase& input) {
  if (!a.rank) std::printf("PARAMETERS\n%sEND PARAMETERS\n",input.parameters.c_str());
  const auto state=coast_state_id(a);
  std::vector<std::uint64_t> stamps(a.rank ? 0 : input.ranks);
  MPI_Gather(&state,1,MPI_UINT64_T,stamps.data(),1,MPI_UINT64_T,0,a.comm);
  if (!a.rank) for (int r=0;r<input.ranks;++r)
    std::printf("INITIAL rank=%d state=%016llx\n",r,static_cast<unsigned long long>(stamps[r]));
}

void open_coast_archive(CoastBlock& a,const ApplicationRunOptions& options,
                        CaseConfig& c,ReactingModel& model,CoastArchive& out) {
  auto& input=out.input;
  const bool resume=!options.restart_directory.empty();
  int ranks=0;
  MPI_Comm_size(a.comm,&ranks);
  local(a,[&] {
    if (input.ranks!=ranks || random_seed_length()!=8 ||
        options.initial_state || options.end_time!=0 || !options.restart_source_case.empty())
      throw std::runtime_error("unsupported partition, clock or random fields");
    bind_jl(a.pdf,input.fields,input.species);
    coast_controls(a,input);
    if (a.acoustic) {
      // The original mechanical-pressure state supplies the Scheme D roots,
      // not a thermodynamic pressure. Require its explicit IJ selection.
      const bool compatible=a.scheme_d ? !input.compressible && a.use_ij : input.compressible;
      if (!compatible || a.pdf.fields!=JlSpecies::fields || a.pdf.species!=JlSpecies::count)
        throw std::runtime_error("acoustic JL4 requires the absolute IEM deck or the fixed TCR deck with IJ");
    }
    // Resident runs only need the input coefficient here. The host never
    // executes the optional four-lane libmvec rate kernel for this path.
    const auto math=options.resident_cuda ? comb::PdfMath::scalar : comb::PdfMath::vector;
    if (!read_coast_chemistry(a,model,input.fuel,input.pressure,math))
      throw std::runtime_error("mechanism initialization");
    model.scheme_d=a.scheme_d;
    model.compressible=a.archive_absolute;
    c.sweeps=input.itnum;
    if (resume) read_coast_manifest(a,options.restart_directory,c);
  });
  if (a.minimum(float(a.use_ij))!=a.maximum(float(a.use_ij)))
    throw std::runtime_error("pressure backend differs across partitions");
  // A new deck has no imported mesh association. Its topology and all
  // cell/face labels are still validated and enter the case signature.
  const auto mesh=read_coast_mesh(a,input.runtime,input.decomp,
      input.read_restart ? input.restart : std::filesystem::path{});
  const auto bc=read_coast_boundary(a,mesh,input.boundary,model,input.cs0,input.feed);
  if (a.acoustic && !options.use_cuda && !options.resident_cuda) {
    a.fuel_patch.assign(bc.fuel.begin(),bc.fuel.end());
    if (!a.rank) std::printf("FUEL_PATCH transport=face normal=+y owners=%d\n",bc.fuel_cells);
  }
  if (a.aligned_gas()) {
    // The JL4 reader accepts one open outlet, prescribed air patches
    // and one immersed gaseous feed. Count the latter exactly once.
    a.feed_rate=0.;
    for (const auto& patch:bc.flows) if (patch.kind=="inlet") a.feed_rate+=patch.target;
  }
  const auto* q=bc.fuel.data()+6;
  for (int j : {JlSpecies::ch4,JlSpecies::h2})
    if (a.minimum(q[j])!=a.maximum(q[j]))
      throw std::runtime_error("inconsistent JL4 inlet composition across partitions");
  local(a,[&] {
    out.ports.bind(a,&mesh);
    if (q[JlSpecies::h2]>0.f) {
      if (a.scheme_d) throw std::runtime_error("thesis progress mapping requires a pure methane feed");
      // Bind the actual inlet mole numbers, enthalpy and density into the
      // block signature before loading a native checkpoint. No extra key
      // on the paired methane path, including imported partition datasets.
      auto* blend=a.arrays["inlet_blend"].allocate<float>(9);
      std::copy_n(q,7,blend);
      blend[7]=bc.fuel[5];
      blend[8]=bc.fuel[a.pdf.patch_width()-1];
      model.reactor.fuel[0]=q[JlSpecies::ch4]>0.f ? JlSpecies::ch4 : JlSpecies::h2;
      model.reactor.fuel[1]=JlSpecies::h2;
    }
    out.layout={{a.nx,a.ny,a.nz},input.fields,
                std::vector<std::string>(JlSpecies::names.begin(),JlSpecies::names.end())};
    out.visit=read_coast_visit(input.vtk,out.layout.species,a.scheme_d,-1,input.turbstat,a.acoustic,input.turbread);
    c.identity=block_id(a,input);
    if (resume) {
      if (c.expected_case!=c.identity)
        throw std::runtime_error("partition, controls, fuel or mechanism mismatch");
      auto root=options.restart_directory;
      if (std::filesystem::is_regular_file(root)) root=root.parent_path();
      a.load(root/("state"+std::to_string(c.step)+a.suffix()),true);
      if (coast_state_id(a)!=c.expected_state)
        throw std::runtime_error("checkpoint state differs from native manifest");
      if (a.acoustic) {
        // load() already registered these arrays in their on-disk order.
        // The absolute pressure is derived from p and P0 after the import.
        const auto history=[&](const char* key,int bytes,int count) {
          if (a.arrays.at(key).shape!=std::array<int,8>{bytes,1,1,count})
            throw std::runtime_error(std::string("invalid acoustic history: ")+key);
        };
        if (a.mean_outlet) history("outlet_speed",sizeof(double),1);
        else if (!a.radiation_outlet) history("acoustic_out",sizeof(float),a.n);
        history("acoustic_mass",sizeof(double),a.n);
        history("acoustic_h",sizeof(double),a.pdf.fields*a.n);
      }
      if (*a.i("istep")!=c.step || *a.i("niter")!=c.sweeps)
        throw std::runtime_error("native archive clock");
    } else {
      allocate_coast_fields(a);
      if (input.read_restart) {
        const auto clock=read_coast_restart(coast_restart_files(input.restart,a.rank),out.layout,
                                           a.f("f"),a.pdf.state_width()*a.n,a.f("p"),a.n);
        *a.i("istep")=c.step=clock.step;
        *a.f("dtim")=clock.dt_s;
        c.time=clock.time_s;
      } else {
        *a.i("istep")=c.step=0;
        *a.f("dtim")=input.time_step_max;
        c.time=0.;
        start_coast_fields(a,bc,input.initial,model);
      }
      *a.i("niter")=c.sweeps;
      seed_coast_thermal(a,bc);
      if (!a.rank) seed_pdf(a,input.seed);
    }
    if (!std::isfinite(*a.f("dtim")) || !(*a.f("dtim")>0) || c.step<0 || options.steps>std::uint64_t(INT32_MAX-c.step) || !(c.time>=0))
      throw std::runtime_error("invalid run interval");
    a.prepare(input.root);
    if (a.scheme_d) {
      if (!resume && !input.read_restart) start_tcr(a);
      else init_tcr(a,input.restart,c.step,resume);
      prepare_tcr(a,mesh);
    }
    model.reactor.dt=a.dt;
    out.initial=c.step;
    out.log.patches=bc.flows;
  });
  if (!resume) {
    if (!prepare_coast_scalars(a) || !recover_coast_chemistry(a,model))
      throw std::runtime_error("initial PDF ghost closure or thermal recovery");
    init_coast_flux(a,bc);
  }
  if (!a.rank) {
    if (a.acoustic)
      std::printf("ACOUSTIC restart_kind=%s reference_Pa=%.9g native_p=gauge_Pa "
                  "fortran_p=%s visit_p=absolute_Pa screen_p=absolute_kPa\n",
                  a.manifest_kind(),input.pressure,a.archive_absolute ? "absolute_Pa" : "mechanical_import_only");
    const auto* w=a.d("wm");
    const double moles=double(q[JlSpecies::ch4])+q[JlSpecies::h2];
    const double oxygen=2.*q[JlSpecies::ch4]+.5*q[JlSpecies::h2];
    const double phi=bc.fuel_rate*oxygen/bc.oxygen_rate;
    const bool blended=q[JlSpecies::h2]>0.f;
    std::printf("CHEMISTRY mechanism=jl4 requested=%s backend=native "
                "reason=linked_orders_low_concentration_and_dual_weights "
                "species=CH4,O2,CO2,CO,H2O,H2,N2\n",input.backend.c_str());
    std::printf("FUEL source=%s basis=%s X_CH4=%.10g X_H2=%.10g Y_CH4=%.10g Y_H2=%.10g "
                "kg_s=%.10g T_K=%.9g rho_kg_m3=%.9g h_J_kg=%.10g phi=%.9g "
                "bilger=%s activation=%s\n",
                input.feed.composition.empty() ? "patch" : "json",
                input.feed.composition.empty() ? "mole" : input.feed.basis.c_str(),
                q[JlSpecies::ch4]/moles,q[JlSpecies::h2]/moles,
                q[JlSpecies::ch4]*w[JlSpecies::ch4],q[JlSpecies::h2]*w[JlSpecies::h2],
                bc.fuel_rate,bc.fuel[a.pdf.flow+a.pdf.scalars],bc.fuel[a.pdf.patch_width()-1],bc.fuel[5],phi,
                blended ? "inlet" : "legacy",
                !blended ? "CH4" : (q[JlSpecies::ch4]>0.f ? "CH4_or_H2" : "H2"));
    std::printf("ARCHIVE format=%s restore=%s grid=%dx%dx%d air=%d fuel=%d outlet=%d "
                "fuel_speed=%.9g reference_s=%.9g cd=%.9g itnum=%d steps=%llu "
                "restart=%d/%d save=%d plot=%d mach_clip=off\n",
                input.json ? "json":"d",resume ? "native":(input.read_restart ? "fortran":"initial"),
                mesh.global[0],mesh.global[1],mesh.global[2],bc.air_faces,bc.fuel_cells,bc.outlet_faces,
                bc.fuel_speed,*a.f("rtime"),input.cd,c.sweeps,
                static_cast<unsigned long long>(options.steps),input.write_restart,input.write_pdf,
                input.stepsave,input.stepplot);
  }
}

// Mechanical pressure is discarded at the acoustic handover. Trace its
// range before that happens, without treating it as an EOS input.
void trace_import_pressure(CoastBlock& a) {
  const auto* flag=a.i("imbflag");
  const auto* p=a.f("p");
  const double empty=std::numeric_limits<double>::lowest();
  double local[]={empty,empty}, range[2]{};
  a.each([&](int j,int,int,int) {
    if (flag[j]!=1) return;
    local[0]=std::max(local[0],-double(p[j]));
    local[1]=std::max(local[1], double(p[j]));
  });
  MPI_Reduce(local,range,2,MPI_DOUBLE,MPI_MAX,0,a.comm);
  if (!a.rank)
    std::printf("ACOUSTIC_IMPORT step=%d source=mechanical min_Pa=%.12g max_Pa=%.12g "
                "thermo_Pa=%.12g flux=reconstructed\n",
                *a.i("istep"),-range[0],range[1],a.back_pressure);
}

// The archived mean is local in space. Use the imported physical mass
// for every component and for the archived fluctuation scale alike.
void trace_import_velocity(CoastBlock& a) {
  using S=CoastSamples;
  const auto* flag=a.i("imbflag");
  const auto* volume=a.f("ajc");
  const auto* mass=a.d("acoustic_mass");
  const auto* density=a.f("field_density");
  const auto* velocity=a.f("f");
  const double seconds=a.has("sample_origin") ? a.d("sample_origin")[0] : 0.;
  const auto* samples=seconds>0. && a.has("sample_cells") ? a.d("sample_cells") : nullptr;
  enum { physical, auxiliary, missing, dx, dy, dz, square, variance, width };
  double local[width]{}, total[width]{};
  if (!samples) local[missing]=1.;
  a.each([&](int j,int x,int y,int z) {
    if (flag[j]!=1) return;
    const double v=std::abs(double(volume[j])), w=v*mass[j];
    local[physical]+=w;
    local[auxiliary]+=v*density[a.pdf.groups*j];
    if (!samples) return;
    const auto cell=std::size_t(x+a.nx*(y+a.ny*z));
    const auto* row=samples+cell*S::stride;
    for (int d=0;d<3;++d) {
      const double du=velocity[j+d*a.n]-row[S::mean+d];
      local[dx+d]+=w*du;
      local[square]+=w*du*du;
      local[variance]+=w*row[S::moment+d];
    }
  });
  MPI_Reduce(local,total,width,MPI_DOUBLE,MPI_SUM,0,a.comm);
  if (a.rank) return;
  const double weight=total[physical];
  std::printf("ACOUSTIC_PRIOR step=%d H_kg=%.13g recovered_aux_kg=%.13g ",
              *a.i("istep"),weight,total[auxiliary]);
  if (total[missing]>0. || !(weight>0.)) {
    std::puts("velocity_history=unavailable");
    return;
  }
  std::printf("velocity_history=time_mean seconds=%.13g du_x_m_s=%.12g du_y_m_s=%.12g "
              "du_z_m_s=%.12g du_rms_m_s=%.12g prior_rms_m_s=%.12g\n",
              seconds,total[dx]/weight,total[dy]/weight,total[dz]/weight,
              std::sqrt(total[square]/weight),std::sqrt(total[variance]/(seconds*weight)));
}
}  // namespace hundun::detail
#endif
