// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "mpi_block_detail.hpp"
#include "chem_coast_range_detail.hpp"
#include "pdf_recovery_detail.hpp"
#include "data_species_detail.hpp"
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <variant>

namespace hundun::detail {

// Named arrays on a structured partition. Descriptors retain lower bounds
// from the import. All offsets used by the kernels are zero-based.
struct BlockArray {
  std::array<int,8> shape{};
  std::variant<std::vector<int>,std::vector<float>,std::vector<double>> values;

  template<class T>
  T* allocate(std::size_t count) {
    if (!count || count>std::size_t(INT32_MAX)) throw std::runtime_error("array size");
    shape={int(sizeof(T)),1,1,int(count)};
    return values.emplace<std::vector<T>>(count).data();
  }
  template<class T> T* get(std::size_t minimum=1) {
    auto& v=std::get<std::vector<T>>(values);
    if (v.size()<minimum) throw std::runtime_error("incomplete state");
    return v.data();
  }
};

enum class PressureLaw { fixed, compressible, acoustic };

struct CoastSprayState;
struct SharedMix;
struct DeviceRun;
struct CoastBlock : BlockExchange {
  using Path=std::filesystem::path;
  std::map<std::string,BlockArray> arrays;
  std::vector<std::string> saved;
  PdfPlan pdf;
  CoastActivation activation;
  bool cpu_reaction{};
  bool variable_gas{},use_ij{},smagorinsky{};
  SharedMix* shared{};
  const CoastSprayState* liquid{}; // prior accepted gas sources during this step
  // Input pressure selects the original boundary tables and initial EOS.
  // The projection can use a different law without changing the input.
  bool archive_absolute{true}, scheme_d{}, acoustic{};
  PressureLaw pressure_law() const noexcept {
    return acoustic ? PressureLaw::acoustic :
           archive_absolute ? PressureLaw::compressible : PressureLaw::fixed;
  }
  bool fixed_pressure() const noexcept { return pressure_law()==PressureLaw::fixed; }
  bool compress_row() const noexcept { return pressure_law()==PressureLaw::compressible; }
  bool smooth_flux() const noexcept { return compress_row() || liquid; }
  bool prescribe_air() const noexcept { return !compress_row() && !routes; }
  bool force_tvd() const noexcept { return !compress_row() && !liquid; }
  const char* pressure_name() const noexcept {
    return acoustic ? "acoustic" : compress_row() ? "compressible" : "fixed";
  }
  PdfRecovery<7,4> acoustic_gas{};
  bool mean_outlet{}, radiation_outlet{}, isentropic_outlet{};
  std::vector<std::pair<int,double>> outlet_sound; // step-start owner and c [m/s]
  // Share the gas scalar time levels without changing spray chemistry.
  bool aligned_gas() const noexcept { return mean_outlet || (radiation_outlet && !liquid); }
  double vapor_rate{}; // globally delivered this step, kg/s
  bool reuse_amg{};
  bool conservative_pdf{};
  // True step-start kinetic energy minus the imposed value (J/kg).
  // Only immersed inlet owners need a correction to the predictor history.
  std::vector<std::pair<int,double>> inlet_kinetic;
  DeviceRun* device{};
  // Boundary data for the CPU pressure-storage gas inlet. Rebuilt from
  // the physical patch on import and on native restart, never from a cell.
  std::vector<float> fuel_patch;
  double feed_rate{}; // kg/s, fresh initialization of the single gas outlet
  double back_pressure{}; // Pa, gauge origin for a pressure-responsive archive
  int pressure_reference{-1}; // local compact index, selected on the outlet owner only
  bool first_tcr_report{true};
  std::string tcr_report; // last PDF stage, diagnostic only
  // The saved arrays have the same layout. Distinguish the advancing
  // law in the manifest, including the one-way change from material work.
  const char* manifest_kind() const noexcept {
    if (conservative_pdf)
      return scheme_d ? "coast-jl4-radiation-tcr-total" : "coast-jl4-radiation-iem-total";
    if (!isentropic_outlet) return restart_kind();
    if (liquid) return "coast-kerosene-isentropic";
    return scheme_d ? "coast-jl4-isentropic-tcr" : "coast-jl4-isentropic-iem";
  }
  const char* restart_kind() const noexcept {
    if (shared) return "coast-gas-shared";
    if (radiation_outlet) {
      if (liquid) return "coast-kerosene-radiation";
      return scheme_d ? "coast-jl4-radiation-tcr" : "coast-jl4-radiation-iem";
    }
    if (liquid) return acoustic ? "coast-kerosene-acoustic" : "coast-kerosene-tcr";
    if (mean_outlet) return scheme_d ? "coast-jl4-mean-tcr" : "coast-jl4-mean-iem";
    if (acoustic) return scheme_d ? "coast-jl4-acoustic-tcr" : "coast-jl4-acoustic-iem";
    if (scheme_d) return "coast-jl4-tcr";
    return variable_gas ? "coast-gas-iem" : "coast-jl4-iem";
  }
  int sy{},sz{},n{};
  float dt{},small{};

  explicit CoastBlock(MPI_Comm group) : BlockExchange{group,0,0,0,0,0,0} {
    MPI_Comm_rank(group,&rank);
  }
  std::string suffix() const {
    auto s=std::to_string(rank);
    return "."+std::string(s.size()<3 ? 3-s.size() : 0,'0')+s+".bin";
  }

  bool has(const std::string& key) const { return arrays.count(key)!=0; }
  int low(const std::string& key) const { return arrays.at(key).shape[2]; }
  int high(const std::string& key) const { return arrays.at(key).shape[3]; }
  float* f(const std::string& key) { return arrays.at(key).get<float>(); }
  double* d(const std::string& key) { return arrays.at(key).get<double>(); }
  int* i(const std::string& key) { return arrays.at(key).get<int>(); }
  template<class Visit> void each(Visit visit) const {
    for (int z=0; z<nz; ++z)
      for (int y=0; y<ny; ++y)
        for (int x=0; x<nx; ++x)
          visit(x+2+(y+2)*sy+(z+2)*sz,x,y,z);
  }
  BlockExchange& linear() { return *this; }
  void exchange(float* x, int depth=2, bool edges=false) {
    transfer(x,2,depth,edges);
  }

  static bool integer(const std::string& key) {
    for (auto k : {"l","m","n","nvp","nvt","nvma","nfo","jo","ko","imbflag","imbmark","imb_geom_source",
                   "ibs","ibn","ibw","ibe","ibl","ibr","tvd","icycl","bilger_format",
                   "istep","niter","tcr_branch","random","last_mix","ibm_wall_function_enabled",
                   "ibm_wall_damping_enabled","ibm_sharp_wall_gc2","ibm_sharp_wall_g1"})
      if (key==k) return true;
    return false;
  }

  void load(const Path& path, bool state) {
    static_assert(sizeof(int)==4 && sizeof(double)==8 && sizeof(float)==4);
    std::ifstream in(path,std::ios::binary);
    if (!in) throw std::runtime_error("cannot open "+path.string());
    auto remaining=std::filesystem::file_size(path);
    while (remaining>0) {
      char name[48]{};
      std::array<int,8> shape{};
      in.read(name,sizeof name);
      in.read(reinterpret_cast<char*>(shape.data()),sizeof shape);
      if (!in || name[47] || !name[0] || shape[1]<1 || shape[1]>3 ||
          (shape[0]!=4 && shape[0]!=8) || remaining<80 || arrays.size()>256)
        throw std::runtime_error("array header");
      remaining-=80;
      std::size_t count=1;
      for (int axis=0; axis<shape[1]; ++axis) {
        auto size=std::int64_t(shape[3+2*axis])-shape[2+2*axis]+1;
        if (size<1 || count>std::size_t(INT32_MAX)/size)
          throw std::runtime_error("array extent");
        count*=size;
      }
      const auto bytes=count*shape[0];
      if (remaining<bytes || has(name)) throw std::runtime_error("invalid array");
      auto& array=arrays[name];
      void* ptr;
      if (shape[0]==8) ptr=array.allocate<double>(count);
      else if (integer(name)) ptr=array.allocate<int>(count);
      else ptr=array.allocate<float>(count);
      in.read(static_cast<char*>(ptr),bytes);
      if (!in) throw std::runtime_error("short state");
      array.shape=shape;
      remaining-=bytes;
      if (state) saved.emplace_back(name);
    }
  }

  void write(const Path& path) const {
    std::ofstream out(path,std::ios::binary|std::ios::trunc);
    for (const auto& key : saved) {
      const auto& a=arrays.at(key);
      char name[48]{};
      std::memcpy(name,key.data(),key.size());
      out.write(name,sizeof name);
      out.write(reinterpret_cast<const char*>(a.shape.data()),sizeof a.shape);
      std::visit([&](const auto& v){
        out.write(reinterpret_cast<const char*>(v.data()),sizeof(v[0])*v.size());
      },a.values);
    }
    out.close();
    if (!out) throw std::runtime_error("checkpoint write");
  }

  void prepare(const Path& root) {
    nx=*i("l")-1; ny=*i("m")-1; nz=*i("n")-1;
    if (nx<2 || ny<2 || nz<2 || nx>100000 || ny>100000 || nz>100000 ||
        (nx+4LL)*(ny+4LL)*(nz+4LL)>INT32_MAX/pdf.patch_width())
      throw std::runtime_error("block extents");
    sy=nx+4; sz=sy*(ny+4); n=sz*(nz+4);
    dt=*f("dtim");small=*f("small");
    for (auto key : {"x","y","z","xv","yv","zv","w1","w2","w3","ajc","cs",
                     "b11","b12","b13","b21","b22","b23","b31","b32","b33",
                     "imbflag_real","imbnormx","imbnormy","imbnormz","imb_wall_dist",
                     "gi","gj","gk","rho","p","temp","drhodp","drhodt","dpdt","q","eps"})
      arrays.at(key).get<float>(n);
    for (auto key : {"imbflag","imbmark"}) arrays.at(key).get<int>(n);
    for (auto key : {"field_density","field_temperature","field_hdot"})
      arrays.at(key).get<float>(pdf.groups*n);
    arrays.at("f").get<float>(pdf.state_width()*n);
    arrays.at("wm").get<double>(pdf.species);
    arrays.at("enth_fg").get<double>(pdf.species);
    // An imported ma_max value may be retained as inactive legacy metadata.
    for (auto key : {"rtime","pdf_mix_cd_value","alpha","uround",
                     "f_c1","f_h1","f_o2","cfl_ok","cflmin","cflmax",
                     "ibm_wall_damping_target_cfl","ibm_wall_damping_max_multiplier"})
      arrays.at(key).get<float>();
    for (auto key : {"istep","niter","bilger_format","ibm_sharp_wall_gc2",
                     "ibm_sharp_wall_g1","ibm_wall_function_enabled","ibm_wall_damping_enabled"})
      arrays.at(key).get<int>();
    arrays.at("fsc").get<float>(pdf.components*n);
    if (has("fsc2")) arrays.at("fsc2").get<float>(pdf.components*n);
    if (has("heat_fg")) arrays.at("heat_fg").get<float>(n);
    arrays.at("fstat").get<float>(6*n);
    arrays.at("rdot").get<double>(pdf.components*n);
    arrays.at("xrand").get<float>(3*pdf.fields);
    if (!rank) arrays.at("random").get<int>(8);
    for (auto key : {"rnorm","tol"}) arrays.at(key).get<float>(pdf.flow+pdf.scalars);
    for (auto key : {"icycl","tvd"}) arrays.at(key).get<int>(pdf.flow+pdf.scalars);
    for (int d=0; d<6; ++d) {
      const int area[]={(ny+4)*(nz+4),(nz+4)*(nx+4),sz};
      const char* mask[]={"ibs","ibn","ibw","ibe","ibl","ibr"};
      const char* patch[]={"fsth","fnth","fwst","fest","flft","frht"};
      arrays.at(mask[d]).get<int>(area[d/2]);
      arrays.at(patch[d]).get<float>(pdf.patch_width()*area[d/2]);
      if (low(patch[d])!=1 || high(patch[d])!=pdf.patch_width()) throw std::runtime_error("patch width");
    }
    for (auto key : {"rhold","pold","rhobar","gam","visc","gam_sgs","fi","fj",
                     "fk","start_gj","dpdx","dpdy","dpdz","dfdx","dfdy","dfdz"})
      arrays[key].allocate<float>(n);
    arrays["fold"].allocate<float>((pdf.flow+pdf.scalars)*n);
    arrays["fbar"].allocate<float>((pdf.flow+pdf.scalars)*n);
    arrays["stochastic_source"].allocate<float>(pdf.scalars*n);
    if (has("inlet")) {
      arrays.at("inlet").get<int>(n);
      return;
    }
    auto* ring=arrays["inlet"].allocate<int>(n);
    std::ifstream in(root/("inlet."+std::to_string(rank)));
    int p;
    while (in>>p) {
      if (p<0 || p>=n || ring[p] || !i("imbflag")[p]) throw std::runtime_error("inlet mask");
      ring[p]=1;
    }
    if (!in.eof()) throw std::runtime_error("missing inlet mask");
  }
};

}  // namespace hundun::detail
