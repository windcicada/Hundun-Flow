// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "app_step_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_coast_visit_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace hundun::detail {

// The bound model owns the array types and extents. Load in place so a
// checkpoint does not require a second full set of stochastic fields or
// invalidate already bound views. The caller discards the block on error.
inline void restore_gas(CoastBlock& a,const std::filesystem::path& path) {
  std::ifstream file(path,std::ios::binary);
  if (!file) throw std::runtime_error("cannot open "+path.string());
  for (const auto& key:a.saved) {
    char label[48]{};
    std::array<int,8> shape{};
    file.read(label,sizeof label);
    file.read(reinterpret_cast<char*>(shape.data()),sizeof shape);
    auto& record=a.arrays.at(key);
    if (!file || label[47] || key!=label || shape!=record.shape)
      throw std::runtime_error("checkpoint descriptor mismatch at "+key);
    std::visit([&](auto& values) {
      const auto bytes=values.size()*sizeof(values[0]);
      file.read(reinterpret_cast<char*>(values.data()),std::streamsize(bytes));
    },record.values);
    if (!file) throw std::runtime_error("incomplete checkpoint field "+key);
  }
  if (file.peek()!=std::ifstream::traits_type::eof() || file.bad())
    throw std::runtime_error("unexpected checkpoint trailer");
}

// Called on a fully allocated phase. The template supplies mesh data,
// boundaries and control tables, never a substitute for a missing history.
// The caller supplies an identity covering the selected mechanism, rates,
// thermodynamic convention and inlet recipe, independent of the run path.
inline void gas_history(CoastBlock& a,CaseConfig& c,
                        const std::filesystem::path& source,std::uint64_t gas_id) {
  if (!gas_id || a.variable_gas || a.has("gas_time"))
    throw std::runtime_error("invalid material checkpoint binding");
  a.variable_gas=true;
  *a.arrays["gas_time"].allocate<float>(1)=c.time;
  // Include the previous physical state and the post-draw random stream.
  // Scratch matrices, midpoint views and halo work buffers are rebuilt.
  for (auto key:{"istep","niter","dtim","gas_time","f","fsc","fstat","rho","p",
                 "temp","dpdt","drhodt","drhodp","gi","gj","gk","q","eps",
                 "field_temperature","field_density","field_hdot","rdot","xrand",
                 "fold","rhold","pold","rhobar","tvd","rnorm"})
    a.saved.emplace_back(key);
  if (!a.rank) a.saved.emplace_back("random");
  for (auto key:{"fsc2","prev_rdot","heat_fg","sumn","cou","diffnum","pec"})
    if (a.has(key)) a.saved.emplace_back(key);
  std::sort(a.saved.begin(),a.saved.end());
  a.saved.erase(std::unique(a.saved.begin(),a.saved.end()),a.saved.end());

  case_input::Hash64 hash;
  hash.text(a.restart_kind());
  hash.integer(gas_id);
  hash.integer(c.identity);
  for (int n:{a.rank,a.blocks_x,a.blocks_z,a.nx,a.ny,a.nz,a.pdf.fields,a.pdf.species,c.sweeps})
    hash.integer(n);
  for (const auto& name:a.pdf.names) hash.text(name);
  for (auto j:a.pdf.order) hash.integer(j);
  // The imported partition path has no original deck fingerprint. Include
  // the actual coordinates, ownership, inlet tables and solver settings.
  for (auto key:{"x","y","z","xv","yv","zv","ajc","w1","w2","w3","cs",
                 "b11","b12","b13","b21","b22","b23","b31","b32","b33",
                 "imbflag","imbmark","imbflag_real","imbnormx","imbnormy",
                 "imbnormz","imb_wall_dist","inlet","ibs","ibn","ibw","ibe",
                 "ibl","ibr","fsth","fnth","fwst","fest","flft","frht",
                 "inlet_rate","inlet_temp","inlet_pressure","inlet_blend",
                 "wm","enth_fg","pdf_mix_cd_value","bilger_format","f_c1",
                 "f_h1","f_o2","rtime","alpha","small","uround","tol","tvd",
                 "icycl","cflmin","cflmax","cfl_ok","ibm_wall_function_enabled",
                 "ibm_wall_damping_enabled","ibm_wall_damping_target_cfl",
                 "ibm_wall_damping_max_multiplier","ibm_sharp_wall_gc2","ibm_sharp_wall_g1"}) {
    if (!a.has(key)) continue;
    const auto& field=a.arrays.at(key);
    hash.text(key);
    hash.bytes(field.shape.data(),sizeof(field.shape));
    std::visit([&](const auto& v){hash.bytes(v.data(),v.size()*sizeof(v[0]));},field.values);
  }
  for (const auto& key:a.saved) {
    const auto& field=a.arrays.at(key);
    const auto& shape=field.shape;
    if (key.empty() || key.size()>=48 || shape[1]<1 || shape[1]>3)
      throw std::runtime_error("invalid checkpoint field "+key);
    std::size_t count=1;
    for (int d=0;d<shape[1];++d) {
      const auto width=std::int64_t(shape[3+2*d])-shape[2+2*d]+1;
      if (width<=0 || count>std::size_t(INT32_MAX)/width)
        throw std::runtime_error("invalid checkpoint extent "+key);
      count*=width;
    }
    std::visit([&](const auto& v){
      if (shape[0]!=int(sizeof(v[0])) || v.size()!=count)
        throw std::runtime_error("checkpoint size mismatch at "+key);
    },field.values);
    hash.text(key);
    hash.integer(field.values.index());
    hash.bytes(shape.data(),sizeof(shape));
  }
  c.identity=hash.finish();
  if (source.empty()) return;
  c.expected_case=c.expected_state=0;
  read_coast_manifest(a,source,c);
  if (c.expected_case!=c.identity)
    throw std::runtime_error("gas mechanism, controls, grid or history layout changed");
  const auto dir=std::filesystem::is_regular_file(source) ? source.parent_path() : source;
  restore_gas(a,dir/("state"+std::to_string(c.step)+a.suffix()));
  if (coast_state_id(a)!=c.expected_state)
    throw std::runtime_error("material checkpoint partition digest mismatch");
  a.dt=*a.f("dtim");
  if (*a.i("istep")!=c.step || *a.i("niter")!=c.sweeps || *a.f("gas_time")!=c.time ||
      !(a.dt>0 && std::isfinite(a.dt)))
    throw std::runtime_error("material checkpoint clock mismatch");
}

// Collective. All arrays retain their native layout and are read only.
bool gas_visit(CoastBlock& a,const CaseConfig& c,const std::filesystem::path& run,
               float reference_pressure_pa);

} // namespace hundun::detail
