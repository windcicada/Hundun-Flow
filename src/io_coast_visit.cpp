// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_visit_detail.hpp"
#include "io_coast_samples_detail.hpp"
#ifdef HUNDUN_COAST_RUNTIME
#include "io_gas_detail.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <system_error>

#include "io_coast_detail.hpp"
#include "turb_vreman_detail.hpp"

namespace hundun::detail {
namespace {

using Path = std::filesystem::path;
static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);

std::string lower(std::string s) {
  for (char& c : s)
    if (c >= 'A' && c <= 'Z') c = char(c - 'A' + 'a');
  return s;
}

bool parse_switch(const std::string& token) {
  for (auto yes : {"true", "t", ".true.", "1", "yes", "y", "on", "enable", "enabled"})
    if (token == yes) return true;
  for (auto no : {"false", "f", ".false.", "0", "no", "n", "off", "disable", "disabled"})
    if (token == no) return false;
  throw std::runtime_error("invalid vtk_output.d switch " + token);
}

std::string domain(int step, int rank) {
  if (step < 0 || step > 99999999 || rank < 0 || rank >= 999)
    throw std::invalid_argument("COAST VisIt step or domain exceeds file format");
  std::ostringstream name;
  name.imbue(std::locale::classic());
  name << "solution." << std::setfill('0') << std::setw(8) << step
       << ".domain." << std::setw(3) << rank << ".vtk";
  return name.str();
}

// Only the index is replaced for a subsequent step. Keep an existing
// snapshot intact on a failed write or an attempt to reuse its step.
template<class Write>
void publish(const Path& path, bool index, Write write) {
  Path tmp = path;
  tmp += ".writing";
  if (std::filesystem::exists(tmp) || (!index && std::filesystem::exists(path)))
    throw std::runtime_error("VisIt output already exists " + path.string());
  std::ofstream out;
  out.imbue(std::locale::classic());
  out.exceptions(std::ios::badbit | std::ios::failbit);
  try {
    out.open(tmp, std::ios::binary);
    write(out);
    out.close();
    std::filesystem::rename(tmp, path);
  } catch (const std::exception& e) {
    out.exceptions(std::ios::goodbit);
    if (out.is_open()) out.close();
    std::error_code ec;
    std::filesystem::remove(tmp, ec);
    throw std::runtime_error(path.string() + ": " + e.what());
  }
}

// The first three planes serve as coordinate and velocity scratch space.
// All scalar planes after the velocity need one overlap layer.
enum Plane { u, v, w, density, pressure, temperature, marker, fraction };
using Planes = std::vector<float*>;

void add_columns(CoastBlock& a,const CoastVisit& request,Planes& field) {
  using C=CoastVisit;
  using S=CoastSamples;
  const auto n=a.n;
  int slot=int(field.size()-request.extra.size());
  for (const auto& column:request.extra) {
    auto* out=field.at(slot++);
    const auto key=column.source;
    if (key==C::owned) {
      a.each([&](int p,int,int,int) {out[p]=1.f;});
    } else if (key==C::volume) {
      auto* v=a.f("ajc");
      a.each([&](int p,int,int,int) {out[p]=std::abs(v[p]);});
    } else if (key==C::gauge || key==C::kappa) {
      std::copy_n(a.f(key==C::gauge ? "p" : "tcr_kappa"),n,out);
    } else if (key>=C::root && key<=C::chem_time) {
      std::copy_n(a.f("tcr_view")+(key-C::root)*n,n,out);
    } else {
      const double* rows=a.d("sample_cells");
      const double duration=a.d("sample_clock")[S::duration];
      const double history=a.has("sample_origin") ? a.d("sample_origin")[0] : 0.;
      const double* species=a.has("sample_species") ? a.d("sample_species") : nullptr;
      if (!(duration>0.)) throw std::runtime_error("VisIt mean requested before statistics start");
      const auto* magnitude=key==C::magnitude ? a.d("sample_magnitude") : nullptr;
      const auto* mask=a.f("imbflag_real");
      a.each([&](int p,int i,int j,int k) {
        if (mask[p]!=1.f) return;
        const auto cell=std::size_t(i+a.nx*(j+a.ny*k));
        const auto* row=rows+S::stride*cell;
        const int d=column.channel;
        const double weight=duration+((d==S::power || d==S::pressure) ? 0. : history);
        if (key==C::species_mean || key==C::species_rms) {
          if (!species) throw std::runtime_error("missing species moments");
          const auto* mix=species+cell*2*a.pdf.species;
          out[p]=float(key==C::species_mean ? mix[d] :
                       std::sqrt(mix[d+a.pdf.species]/(duration+history)));
        } else if (key==C::magnitude) out[p]=float(magnitude[cell]);
        else if (key==C::ordinary) out[p]=float(row[S::mean+d]);
        else if (key==C::favre) out[p]=float(row[S::favre+d]);
        else if (key==C::variance) out[p]=float(row[S::moment+d]/weight);
        else if (key==C::rms) out[p]=float(std::sqrt(row[S::moment+d]/weight));
        else out[p]=float(row[S::mass_moment+d]/row[S::density_time]);
      });
    }
  }
}

void prepare(CoastBlock& a, std::vector<float>& data, Planes& field,const CoastVisit& fields) {
  const int n = a.n;
  const int heat=fraction+a.pdf.species;
  const int extra=a.variable_gas ? 4+a.pdf.species : (a.scheme_d ? 3 : 0);
  field.resize(heat+1+extra+fields.extra.size());
  data.resize(field.size() * n);
  for (std::size_t d = 0; d < field.size(); ++d) field[d] = data.data() + d * n;
  std::copy_n(a.f("rho"), n, field[density]);
  // Keep 02_Static_pressure absolute in Pa when the solver advances gauge p.
  const char* key=a.acoustic ? "absolute_p" : "p";
  std::copy_n(a.arrays.at(key).get<float>(n), n, field[pressure]);
  std::copy_n(a.f("temp"), n, field[temperature]);
  const float* flag = a.f("imbflag_real");
  const float* mean = a.f("fsc");
  const double* mass = a.d("wm");
  const float* release = a.has("heat_fg") ? a.f("heat_fg") : nullptr;
  const float* hdot = a.f("field_hdot");
  for (int p = 0; p < n; ++p) {
    field[marker][p] = flag[p] == 1.f ? 1.f : 0.f;
    for (int j = 0; j < a.pdf.species; ++j) {
      const float q=mean[a.pdf.components*p+j];
      field[fraction+j][p] = a.variable_gas ? float(q*mass[j]) : q*static_cast<float>(mass[j]);
    }
    if (release) {
      field[heat][p] = release[p];
    } else {
      float sum = 0.f;
      for (int s = 1; s <= a.pdf.fields; ++s) sum += hdot[a.pdf.groups * p + s];
      field[heat][p] = sum / float(a.pdf.fields);
    }
  }
  if (a.scheme_d) {
    int slot=heat;
    for (auto name:{"tcr_kappa","tcr_eta","tcr_status"})
      std::copy_n(a.f(name),n,field[++slot]);
  }
  add_columns(a,fields,field);
  if (!a.variable_gas) return;
  const int ns=a.pdf.species, width=a.pdf.components;
  const float* variance=a.f("fsc2");
  const auto* mixture=a.f("f")+4*n;
  for (int p=0;p<n;++p) {
    field[heat+1][p]=mixture[p];
    field[heat+2][p]=mean[width*p+ns];
    field[heat+3][p]=variance[width*p+ns];
    for (int j=0;j<ns;++j)
      field[heat+4+j][p]=float(variance[width*p+j]*mass[j]*mass[j]);
  }
  // The normal writer retains one overlap layer and marks only ghost
  // edges. Give statistics code an exact ownership mask on the same grid.
  if (a.shared) std::copy_n(a.f("mix_history"),n,field[heat+4+ns]);
  else a.each([&](int p,int,int,int){field.back()[p]=1.f;});
}

// Legacy VTK uses big-endian binary floats, interleaved for vectors,
// with no Fortran record markers. The visible box includes one halo.
class Grid {
 public:
  Grid(std::ostream& out, const CoastBlock& a) : out_(out) {
    const int ni = a.nx + 2, nj = a.ny + 2, nk = a.nz + 2;
    const int count = ni * nj * nk;
    cells_.reserve(count);
    ghost_.reserve(count);
    bytes_.reserve(12 * std::size_t(count));
    for (int k = 1; k <= nk; ++k)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) {
          cells_.push_back(i + j * a.sy + k * a.sz);
          const int faces = (i == 1 || i == ni) + (j == 1 || j == nj) + (k == 1 || k == nk);
          ghost_.push_back(faces >= 2 ? 1 : 0);
        }
    out_ << "# vtk DataFile Version 2.0\nDB_COLLINEAR, $oplist$=ghostzones\n"
            "BINARY\nDATASET STRUCTURED_GRID\nDIMENSIONS"
         << std::setw(6) << ni << std::setw(6) << nj << std::setw(6) << nk
         << "\nPOINTS" << std::setw(10) << count << " float\n";
  }

  void points(const Planes& field) {
    emit(field.data(), 3);
    out_ << "POINT_DATA" << std::setw(10) << cells_.size() << '\n';
    for (auto name : {"avtGhostNodes", "vtkGhostType"}) {
      out_ << "SCALARS " << name << " unsigned_char 1\nLOOKUP_TABLE default\n";
      out_.write(ghost_.data(), static_cast<std::streamsize>(ghost_.size()));
      out_.put('\n');
    }
  }

  void velocity(const std::string& name, const Planes& field) {
    out_ << "VECTORS " << name << "   float\n";
    emit(field.data(), 3);
  }

  void scalar(const std::string& name, const Planes& field, int d) {
    out_ << "SCALARS " << name << " float 1\nLOOKUP_TABLE default\n";
    emit(field.data() + d, 1);
  }

 private:
  void emit(float* const* field, int components) {
    bytes_.clear();
    for (int p : cells_) {
      for (int d = 0; d < components; ++d) {
        const float x = field[d][p];
        if (!std::isfinite(x)) throw std::runtime_error("non-finite VisIt value");
        std::uint32_t word;
        std::memcpy(&word, &x, sizeof(word));
        for (int shift : {24, 16, 8, 0}) bytes_.push_back(static_cast<unsigned char>(word >> shift));
      }
    }
    out_.write(reinterpret_cast<const char*>(bytes_.data()),
               static_cast<std::streamsize>(bytes_.size()));
    out_.put('\n');
  }

  std::ostream& out_;
  std::vector<int> cells_;
  std::vector<char> ghost_;
  std::vector<unsigned char> bytes_;
};

CoastVisit visit_fields(const std::vector<std::string>& species, bool material) {
  if (species.empty()) throw std::invalid_argument("missing VisIt species binding");
  CoastVisit fields{{"01_Velocity", "01_Velocity_U", "01_Velocity_V", "01_Velocity_W",
                     "02_Density", "02_Static_pressure", "02_Temperature", "07_IBM_cell_type"},{}};
  fields.names.resize(fraction+species.size()+2);
  fields.names.back() = "04_Heat_release_rate";
  for (std::size_t j = 0; j < species.size(); ++j) {
    const auto& s = species[j];
    if (s.empty() || s.size() > (material ? 255U : 12U) ||
        s.find_first_of(" \t\r\n#!,") != std::string::npos)
      throw std::invalid_argument("invalid COAST VisIt species name");
    fields.names[fraction + 1 + j] = "03_Y_" + s;
  }
  if (material) {
    fields.names.emplace_back("05_Mixture_fraction");
    fields.names.emplace_back("05_Enthalpy");
    fields.names.emplace_back("05_Var_Enthalpy");
    for (const auto& name:species) fields.names.push_back("03_Var_Y_"+name);
    fields.names.emplace_back("07_Owned");
  }
  return fields;
}
} // namespace

CoastVisit shared_visit(const std::vector<std::string>& species) {
  using C=CoastVisit;
  auto fields=visit_fields(species,true);
  fields.names.back()="06_TCR_s_kappa";
  auto add=[&](const char* name,C::Source source) {
    fields.names.emplace_back(name);
    fields.extra.push_back({source});
  };
  add("06_TCR_kappa_eff",C::kappa);
  add("06_TCR_root_flag",C::root);
  add("06_TCR_eta",C::eta);
  add("06_TCR_reaction_ratio",C::ratio);
  add("07_Cell_volume",C::volume);
  add("07_Owned",C::owned);
  return fields;
}

CoastVisit read_coast_visit(const Path& config, const std::vector<std::string>& species, bool scheme_d,
                            int vapor,bool stats,bool acoustic,bool prior) {
  CoastVisit fields=visit_fields(species,false);
  if (scheme_d) {
    fields.names.emplace_back("06_TCR_kappa");
    fields.names.emplace_back("06_TCR_online_eta");
    fields.names.emplace_back("06_TCR_online_root_status");
  }
  std::map<std::string, bool> active;
  for (const auto& name : fields.names)
    if (!active.emplace(lower(name), false).second)
      throw std::invalid_argument("ambiguous COAST VisIt species name");
  std::ifstream file(config);
  if (!file) throw std::runtime_error("cannot open " + config.string());
  bool by_default = true;
  std::string line;
  int number = 0;
  while (std::getline(file, line)) {
    ++number;
    line = lower(line.substr(0, line.find_first_of("!#")));
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream row(line);
    std::string key, value, extra;
    if (!(row >> key)) continue;
    if (!(row >> value) || (row >> extra))
      throw std::runtime_error(config.string() + ": invalid line " + std::to_string(number));
    if (key == "default") by_default = parse_switch(value);
    else if (key == "enable" || key == "disable") active[value] = key == "enable";
    else if (key == "vtk_diag_level") {
      if (value!="1" && !(vapor>=0 && value=="2"))
        throw std::runtime_error("unsupported vtk_diag_level " + value);
    } else if (vapor>=0 && (key=="write_tcr_diag" || key=="write_iem_diag")) {
      // Group switches in the original deck permit diagnostics; individual
      // enable records still determine which channels are actually emitted.
      if (!parse_switch(value) && key=="write_tcr_diag") active["tcr_disabled"]=true;
    } else active[key] = parse_switch(value);
  }
  if (!file.eof() || file.bad()) throw std::runtime_error("error reading " + config.string());
  if (by_default) throw std::runtime_error("COAST VisIt requires explicit default false");
  for (auto& name : fields.names) {
    auto it = active.find(lower(name));
    if (!it->second) name.clear();
    active.erase(it);
  }
  using C=CoastVisit;
  const auto add=[&](const std::string& name,C::Source source,int component=0,bool required=false) {
    const auto found=active.find(lower(name));
    const bool enabled=found!=active.end() && found->second;
    if (found!=active.end()) active.erase(found);
    if (!enabled && !required) return;
    fields.names.push_back(name);
    fields.extra.push_back({source,component});
  };
  if (vapor>=0) {
    add("06_TCR_kappa_eff",C::kappa);
    add("06_TCR_root_flag",C::root);
    add("06_TCR_eta",C::eta);
    add("06_TCR_reaction_ratio",C::ratio);
    add("06_TCR_tau_flow",C::flow_time);
    add("06_TCR_tau_chem_rep",C::chem_time);
  }
  if (acoustic) add("02_Gauge_pressure",C::gauge);
  if (stats) {
    const std::string name=vapor>=0 ? "03_"+species.at(vapor) : "03_Fuel";
    const std::string prefixes[]={"05_U","05_V","05_W","02_Temperature","02_Pressure",name,"04_Heat_release_rate"};
    for (int i=0;i<CoastSamples::width;++i) {
      add(prefixes[i]+"_mean",C::ordinary,i);
      add(prefixes[i]+"_variance",C::variance,i);
      add(prefixes[i]+"_rms",C::rms,i);
      add(prefixes[i]+"_favre",C::favre,i);
      add(prefixes[i]+"_favre_variance",C::mass_variance,i);
    }
    if (prior && vapor>=0) {
      const bool heat=std::find(fields.names.begin(),fields.names.end(),
                                "04_Heat_release_rate_mean")!=fields.names.end();
      add("04_Heat_release_rate_magnitude_mean",C::magnitude,0,heat);
    }
    if (prior) for (int s=0;s<int(species.size());++s) {
      if (s==vapor) continue;
      add("03_"+species[s]+"_mean",C::species_mean,s);
      add("03_"+species[s]+"_rms",C::species_rms,s);
    }
  }
  if (stats || vapor>=0) {
    fields.names[marker+1]="07_IBM_cell_type";
    add("07_Cell_volume",C::volume,0,true);
    add("07_Owned",C::owned,0,true);
  }
  if (active.erase("tcr_disabled"))
    for (const auto& name:fields.names)
      if (name.find("06_TCR_")==0) throw std::runtime_error("TCR diagnostics disabled by deck");
  for (const auto& entry : active)
    if (entry.second) throw std::runtime_error("unsupported COAST VisIt field " + entry.first);
  return fields;
}

void write_coast_visit_block(const Path& directory, CoastBlock& a, const CoastVisit& fields,
                             int step, float reference_pressure_pa) {
  Planes field{};
  std::vector<float> data;
  std::exception_ptr error;
  Path path;
  const int heat=fraction+a.pdf.species;
  const int last=heat+int(fields.extra.size())+(a.variable_gas ? 4+a.pdf.species : (a.scheme_d ? 3 : 0));
  const int channels=last+1-density-int(fields.names.back()=="07_Owned");
  try {
    path = directory / domain(step, a.rank);
    if (fields.names.size()!=std::size_t(last+2) || *a.i("istep") != step || !std::isfinite(reference_pressure_pa) ||
        reference_pressure_pa <= 0.f)
      throw std::invalid_argument("invalid COAST VisIt step or reference pressure");
    prepare(a, data, field,fields);
    const std::size_t count = std::size_t(channels) * std::max(a.nx, a.nz) * a.ny;
    a.outgoing.reserve(count);
    a.incoming.reserve(count);
  } catch (...) {
    error = std::current_exception();
  }
  if (a.minimum(error ? 0.f : 1.f) == 0.f) {
    if (error) std::rethrow_exception(error);
    throw std::runtime_error("COAST VisIt preparation failed on another rank");
  }
  a.linear().exchange(field.data() + density, channels, 2, 1);
  const auto bc = predictor_boundary(a);
  publish(path, false, [&](std::ostream& out) {
    Grid grid(out, a);
    for (int d = u; d <= w; ++d) {
      std::copy_n(bc.coordinate[d], a.n, field[d]);
      bc.edges(field[d]);
    }
    grid.points(field);
    const float* velocity = a.f("f");
    const float* flag = a.f("imbflag_real");
    if (!fields.names.front().empty()) {
      for (int d = u; d <= w; ++d) {
        std::copy_n(velocity + d * a.n, a.n, field[d]);
        bc.edges(field[d]);
      }
      grid.velocity(fields.names.front(), field);
    }
    // The vector uses the committed velocities. The scalar components
    // receive the same immersed-cell mask as the other scalar fields.
    for (int d = u; d <= last; ++d) {
      const auto& name = fields.names[d + 1];
      if (name.empty()) continue;
      if (name=="07_Owned") {
        grid.scalar(name,field,d);
        continue;
      }
      if (d <= w) std::copy_n(velocity + d * a.n, a.n, field[d]);
      if (d != marker)
        for (int p = 0; p < a.n; ++p)
          if (flag[p] != 1.f) field[d][p] = d == pressure ? reference_pressure_pa : 0.f;
      bc.edges(field[d]);
      grid.scalar(name, field, d);
    }
  });
}

void write_coast_visit_index(const Path& directory, int step, int ranks) {
  if (ranks < 1 || ranks > 999)
    throw std::invalid_argument("COAST VisIt requires 1..999 domains");
  publish(directory / "solution.visit", true, [&](std::ostream& out) {
    out << "!NBLOCKS " << std::setw(3) << ranks << '\n';
    for (int rank = 0; rank < ranks; ++rank) {
      const auto name = domain(step, rank);
      const auto path = directory / name;
      if (!std::filesystem::is_regular_file(path) || std::filesystem::file_size(path) == 0)
        throw std::runtime_error("missing VisIt block " + name);
      out << name << '\n';
    }
  });
}

#ifdef HUNDUN_COAST_RUNTIME
namespace {
// Offsets count owned cells from zero. VTK point (1,1,1) is the first
// owned cell in each block; a single halo on every face is excluded.
void write_partitions(const Path& dir,const CoastBlock& a,const CaseConfig& c,
                      const std::vector<int>& shapes,const std::string& suffix="") {
  if (a.routes) {
    // Multi-block face ranges do not define a Cartesian rank lattice.
    // Coordinates, ownership and local extents are authoritative.
    publish(dir/("partitions"+suffix+".csv"),false,[&](std::ostream& out) {
      out<<"step,time_s,dt_s,rank,file,nx,ny,nz,halo\n"<<std::setprecision(9);
      for (std::size_t r=0;r<shapes.size()/3;++r) {
        const auto* n=shapes.data()+3*r;
        out<<c.step<<','<<c.time<<','<<a.dt<<','<<r<<','<<domain(c.step,int(r))<<','
           <<n[0]<<','<<n[1]<<','<<n[2]<<",1\n";
      }
    });
    return;
  }
  std::vector<int> x(a.blocks_x+1),z(a.blocks_z+1);
  for (int i=0;i<a.blocks_x;++i) x[i+1]=x[i]+shapes[3*i];
  for (int k=0;k<a.blocks_z;++k) z[k+1]=z[k]+shapes[3*k*a.blocks_x+2];
  publish(dir/("partitions"+suffix+".csv"),false,[&](std::ostream& out) {
    out<<"step,time_s,dt_s,rank,file,i0,j0,k0,nx,ny,nz,halo\n"<<std::setprecision(9);
    for (int r=0;r<a.blocks_x*a.blocks_z;++r) {
      const auto* n=shapes.data()+3*r;
      const int i=r%a.blocks_x,k=r/a.blocks_x;
      if (n[0]!=x[i+1]-x[i] || n[1]!=a.ny || n[2]!=z[k+1]-z[k])
        throw std::runtime_error("nonconforming structured VisIt partitions");
      out<<c.step<<','<<c.time<<','<<a.dt<<','<<r<<','<<domain(c.step,r)<<','
         <<x[i]<<",0,"<<z[k]<<','<<n[0]<<','<<n[1]<<','<<n[2]<<",1\n";
    }
  });
}

void write_units(const Path& dir,const CoastVisit& fields,const std::string& suffix="") {
  publish(dir/("fields"+suffix+".csv"),false,[&](std::ostream& out) {
    out<<"name,unit,components\nPOINTS,m,3\navtGhostNodes,1,1\nvtkGhostType,1,1\n";
    for (const auto& name:fields.names) {
      if (name.empty()) continue;
      std::string unit="1";
      if (name.find("01_Velocity")==0 || name.find("05_U_")==0 ||
          name.find("05_V_")==0 || name.find("05_W_")==0) unit="m/s";
      else if (name=="02_Static_pressure" || name=="02_Gauge_pressure" ||
               name.find("02_Pressure")==0) unit="Pa";
      else if (name.find("02_Temperature")==0) unit="K";
      else if (name=="02_Density") unit="kg/m^3";
      else if (name.find("04_Heat_release_rate")==0) unit="W/m^3";
      else if (name.find("06_TCR_tau_")==0) unit="s";
      else if (name=="07_Cell_volume") unit="m^3";
      else if (name=="05_Enthalpy") unit="J/kg";
      else if (name=="05_Var_Enthalpy") unit="(J/kg)^2";
      if (name.find("_variance")!=std::string::npos && unit!="1") unit="("+unit+")^2";
      out<<name<<','<<unit<<','<<(name=="01_Velocity" ? 3 : 1)<<'\n';
    }
  });
}
} // namespace

void write_coast_visit_meta(const Path& dir,CoastBlock& a,const CaseConfig& c,
                            const CoastVisit& fields,const std::vector<int>& shapes) {
  const auto suffix="."+std::to_string(c.step);
  write_partitions(dir,a,c,shapes,suffix);
  write_units(dir,fields,suffix);
  if (a.has("sample_origin")) {
    const double* prior=a.d("sample_origin");
    const double elapsed=a.d("sample_clock")[CoastSamples::duration];
    publish(dir/("history"+suffix+".csv"),false,[&](std::ostream& out) {
      out<<"old_step,old_duration_s,mean_s,pressure_mean_s,favre_s,pressure_power_moment_s,signed_power_mean_s,magnitude_mean_s\n"
         <<std::setprecision(17)<<prior[1]<<','<<prior[0]<<','<<prior[0]+elapsed<<','
         <<(a.acoustic ? elapsed : prior[0]+elapsed)<<','<<elapsed<<','<<elapsed<<','
         <<(a.liquid ? elapsed : prior[0]+elapsed)<<','<<(a.liquid ? prior[0]+elapsed : 0.)<<'\n';
    });
  }
  publish(dir/("clock"+suffix+".csv"),false,[&](std::ostream& out) {
    const auto* clock=a.has("sample_clock") ? a.d("sample_clock") : nullptr;
    out<<"step,time_s,dt_s,first,count,duration_s,probes,pressure,tcr_species\n"
       <<std::setprecision(17)<<c.step<<','<<c.time<<','<<a.dt<<',';
    for (auto index:{CoastSamples::first,CoastSamples::count,CoastSamples::duration,CoastSamples::probes})
      out<<(clock ? clock[index] : 0.)<<',';
    out<<(a.fixed_pressure() ? "gauge" : "absolute")<<','
       <<(a.liquid ? a.pdf.names.at(a.pdf.inverse.at(3)) : "")<<'\n';
  });
}

bool gas_visit(CoastBlock& a,const CaseConfig& c,const Path& run,float reference_pressure_pa) {
  const int ranks=a.blocks_x*a.blocks_z;
  std::vector<int> shapes;
  CoastVisit fields;
  Path dir;
  bool ok=true;
  try {
    if (!a.variable_gas || !a.has("fsc2") || a.pdf.species!=int(a.pdf.names.size()))
      throw std::runtime_error("missing material fields");
    a.arrays.at("fsc2").get<float>(std::size_t(a.pdf.components)*a.n);
    std::vector<std::string> phase(a.pdf.species);
    for (int j=0;j<a.pdf.species;++j) phase.at(a.pdf.order.at(j))=a.pdf.names[j];
    fields=visit_fields(phase,true);
    dir=run/"Visit"/std::to_string(c.step);
    if (!a.rank) {
      shapes.resize(3*ranks);
      if (!std::filesystem::create_directories(dir))
        throw std::runtime_error("VisIt step exists "+dir.string());
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr,"VisIt rank=%d %s\n",a.rank,e.what());
    ok=false;
  }
  if (!a.minimum(ok)) return false;
  const int shape[]={a.nx,a.ny,a.nz};
  ok=MPI_Gather(shape,3,MPI_INT,shapes.data(),3,MPI_INT,0,a.comm)==MPI_SUCCESS;
  if (!a.minimum(ok)) return false;
  try {
    write_coast_visit_block(dir,a,fields,c.step,reference_pressure_pa);
  } catch (const std::exception& e) {
    std::fprintf(stderr,"VisIt rank=%d %s\n",a.rank,e.what());
    ok=false;
  }
  if (!a.minimum(ok)) return false;
  if (!a.rank) try {
    write_partitions(dir,a,c,shapes);
    write_units(dir,fields);
    write_coast_visit_index(dir,c.step,ranks);
    std::printf("VISIT step=%d time_s=%.10g ranks=%d species=%d path=%s\n",
                c.step,c.time,ranks,a.pdf.species,(dir/"solution.visit").string().c_str());
  } catch (const std::exception& e) {
    std::fprintf(stderr,"VisIt %s\n",e.what());
    ok=false;
  }
  return a.minimum(ok)!=0.f;
}
#endif

}  // namespace hundun::detail
