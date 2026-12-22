// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "io_coast_visit_detail.hpp"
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

void prepare(CoastBlock& a, std::vector<float>& data, Planes& field) {
  const int n = a.n;
  const int heat=fraction+a.pdf.species;
  const int extra=a.variable_gas ? 4+a.pdf.species : (a.scheme_d ? 3 : 0);
  field.resize(heat+1+extra);
  data.resize(field.size() * n);
  for (std::size_t d = 0; d < field.size(); ++d) field[d] = data.data() + d * n;
  std::copy_n(a.f("rho"), n, field[density]);
  std::copy_n(a.f("p"), n, field[pressure]);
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
  a.each([&](int p,int,int,int){field.back()[p]=1.f;});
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
                     "02_Density", "02_Static_pressure", "02_Temperature", "07_IBM_cell_type"}};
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

CoastVisit read_coast_visit(const Path& config, const std::vector<std::string>& species, bool scheme_d) {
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
      if (value != "1") throw std::runtime_error("unsupported vtk_diag_level " + value);
    } else active[key] = parse_switch(value);
  }
  if (!file.eof() || file.bad()) throw std::runtime_error("error reading " + config.string());
  if (by_default) throw std::runtime_error("COAST VisIt requires explicit default false");
  for (auto& name : fields.names) {
    auto it = active.find(lower(name));
    if (!it->second) name.clear();
    active.erase(it);
  }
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
  const int last=heat+(a.variable_gas ? 4+a.pdf.species : (a.scheme_d ? 3 : 0));
  const int channels=last+1-density-int(a.variable_gas);
  try {
    path = directory / domain(step, a.rank);
    if (fields.names.size()!=std::size_t(last+2) || *a.i("istep") != step || !std::isfinite(reference_pressure_pa) ||
        reference_pressure_pa <= 0.f)
      throw std::invalid_argument("invalid COAST VisIt step or reference pressure");
    prepare(a, data, field);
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
      if (a.variable_gas && d==last) {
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
                      const std::vector<int>& shapes) {
  std::vector<int> x(a.blocks_x+1),z(a.blocks_z+1);
  for (int i=0;i<a.blocks_x;++i) x[i+1]=x[i]+shapes[3*i];
  for (int k=0;k<a.blocks_z;++k) z[k+1]=z[k]+shapes[3*k*a.blocks_x+2];
  publish(dir/"partitions.csv",false,[&](std::ostream& out) {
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

void write_units(const Path& dir,const CoastVisit& fields) {
  publish(dir/"fields.csv",false,[&](std::ostream& out) {
    out<<"name,unit,components\nPOINTS,m,3\navtGhostNodes,1,1\nvtkGhostType,1,1\n";
    for (const auto& name:fields.names) {
      const char* unit="1";
      if (name.find("01_Velocity")==0) unit="m/s";
      else if (name=="02_Static_pressure") unit="Pa";
      else if (name=="02_Temperature") unit="K";
      else if (name=="02_Density") unit="kg/m^3";
      else if (name=="04_Heat_release_rate") unit="W/m^3";
      else if (name=="05_Enthalpy") unit="J/kg";
      else if (name=="05_Var_Enthalpy") unit="(J/kg)^2";
      out<<name<<','<<unit<<','<<(name=="01_Velocity" ? 3 : 1)<<'\n';
    }
  });
}
} // namespace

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
