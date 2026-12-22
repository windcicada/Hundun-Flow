// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "bc_coast_detail.hpp"
#include "chem_coast_detail.hpp"
#include "io_coast_case_detail.hpp"
#include "io_coast_detail.hpp"
#include "io_coast_mesh_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "turb_vreman_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace hundun::detail {
namespace {

using State = decltype(CoastBoundary::initial);
using Words = std::vector<std::string>;
using Values = std::array<float, 2>;
using Coords = std::array<const float*, 3>;
constexpr int temp = JlSpecies::patch-3, pressure = temp+1, density = temp+2;

void check(bool valid, const std::string& message) {
  if (!valid) throw std::runtime_error("COAST boundary: " + message);
}

float number(const std::string& token) {
  std::size_t len = 0;
  const float value = std::stof(token, &len);
  check(len == token.size() && std::isfinite(value), "invalid value " + token);
  return value;
}

// Read the original patch grammar. Inlet velocity has two independent
// declarations: the vector and its optional wall-normal model.
struct Dictionary {
  std::map<std::string, Words> data;

  void put(const std::string& key, const Words& value) {
    check(data.emplace(key, value).second, "duplicate key " + key);
  }

  void read(std::istream& in, const std::string& prefix = {}, int depth = 0) {
    check(depth < 5, "invalid dictionary nesting");
    std::string key, token;
    while (in >> key) {
      if (key == "}") return;
      Words values;
      while (in >> token && token != "{" && token != ";") {
        check(token != "}", "missing semicolon after " + key);
        if (token != "(" && token != ")") values.push_back(token);
      }
      check(bool(in), "incomplete entry " + key);
      if (token == "{") {
        if (!values.empty()) put(prefix + key, values);
        read(in, prefix + key + ".", depth + 1);
      } else {
        check(!values.empty(), "empty entry " + key);
        if (key == "u" && values.front() == "model") key = "u.model";
        put(prefix + key, values);
      }
    }
    throw std::runtime_error("unterminated COAST boundary dictionary");
  }

  Words take(const std::string& key) {
    auto it = data.find(key);
    check(it != data.end(), "missing " + key);
    auto values = std::move(it->second);
    data.erase(it);
    return values;
  }
  bool has(const std::string& key) const { return data.count(key) != 0; }
  std::string word(const std::string& key) {
    const auto v = take(key);
    check(v.size() == 1, "invalid " + key);
    return v[0];
  }
  void expect(const std::string& key, const std::string& value) {
    check(word(key) == value, "unsupported " + key);
  }
  float fixed(const std::string& key) {
    const auto v = take(key);
    check(v.size() == 2 && v[0] == "fixedvalue", "expected fixedValue for " + key);
    return number(v[1]);
  }
  Values pair(const std::string& key) {
    const auto v = take(key);
    check(v.size() == 2, "invalid pair " + key);
    return {number(v[0]), number(v[1])};
  }
  float velocity() {
    const auto v = take("u");
    check(v.size() == 4 && v[0] == "fixedvalue" && number(v[1]) == 0.f &&
          number(v[3]) == 0.f, "expected y-directed fixed velocity");
    return number(v[2]);
  }
  void finish() const {
    if (!data.empty()) throw std::runtime_error("unsupported COAST boundary key " + data.begin()->first);
  }
};

std::istringstream tokens(const std::filesystem::path& config) {
  std::ifstream in(config);
  check(bool(in), "cannot open " + config.string());
  std::string text, line;
  while (std::getline(in, line)) {
    for (char c : line) {
      if (c == '#') break;
      if (c == '\'' || c == '"') continue;
      if (c >= 'A' && c <= 'Z') c = char(c - 'A' + 'a');
      if (c == '{' || c == '}' || c == '(' || c == ')' || c == ';') {
        text += ' '; text += c; text += ' ';
      } else text += c;
    }
    text += ' ';
  }
  check(in.eof() && !in.bad(), "cannot read " + config.string());
  return std::istringstream(text);
}

int geometry_id(const std::string& path) {
  std::int64_t hash = 0;
  for (unsigned char c : path) hash = (131 * hash + c) % 900000000;
  return int(hash) + 100000000;
}

struct Inlet {
  int label{};
  Values center{}, radius{}, axial{};
  State state{};
  float rate{}, sound{}, speed{}, capacity{};
  std::vector<int> selected;
};

// A JSON feed may replace the original CH4 template. Once a custom blend
// is present on the patch, reject a second potentially conflicting source.
std::array<float,7> fuel_volume(Dictionary& dict, const CoastFuel& feed, const double* weight) {
  std::array<float,7> volume{};
  for (int j : {JlSpecies::ch4,JlSpecies::h2}) {
    const auto key=j==JlSpecies::ch4 ? "composition.ch4" : "composition.h2";
    if (dict.data.count(key)) volume[j]=number(dict.word(key));
  }
  if (feed.composition.empty()) return volume;
  check(volume[JlSpecies::ch4]>0.f && volume[JlSpecies::h2]==0.f,
        "fuel.composition requires an unblended CH4 patch template");
  std::array<double,7> moles{};
  double sum=0.;
  for (int j : {JlSpecies::ch4,JlSpecies::h2}) {
    const auto part=feed.composition.find(JlSpecies::names[j]);
    if (part==feed.composition.end()) continue;
    moles[j]=feed.basis=="mass" ? part->second/weight[j] : part->second;
    check(part->second==0. || moles[j]>0.,"fuel amount outside supported precision");
    sum+=moles[j];
  }
  check(std::isfinite(sum) && sum>0.,"empty or invalid fuel composition");
  for (int j : {JlSpecies::ch4,JlSpecies::h2}) {
    volume[j]=float(moles[j]/sum);
    check(moles[j]==0. || volume[j]>0.f,"fuel fraction outside supported precision");
  }
  return volume;
}

// In this profile transport weights and the NASA enthalpy table belong
// to the flow model. Kinetic weights are deliberately independent.
void composition(Inlet& patch, Dictionary& dict, bool immersed,
                 const ReactingModel& model, const double* weight, const CoastFuel& feed) {
  dict.expect("composition", "volumefraction");
  dict.expect("composition.normalize", "true");
  std::array<float, 7> volume{};
  if (immersed) volume = fuel_volume(dict,feed,weight);
  else {
    volume[1] = number(dict.word("composition.o2"));
    volume[6] = number(dict.word("composition.n2"));
  }
  float total = 0.f;
  for (float x : volume) {
    check(x >= 0.f, "negative inlet fraction");
    total += x;
  }
  check(total > 0.f && std::isfinite(total), "invalid inlet composition");
  const auto& table = model.thermal.table;
  const double gas = model.thermal.gas_constant;
  const double t = patch.state[temp];
  double molar_mass = 0.;
  for (int j = 0; j < JlSpecies::count; ++j) molar_mass += double(volume[j] / total) * weight[j];
  check(molar_mass > 0. && gas > 0., "invalid thermal data");
  std::array<double, 6> coeff{};
  double moles = 0.;
  for (int j = 0; j < JlSpecies::count; ++j) {
    const double q = double(volume[j] / total) / molar_mass;
    check(volume[j]==0.f || float(q)>0.f,"composition lost during mole conversion");
    const auto& c = t > table[j].split ? table[j].high : table[j].low;
    for (int k = 0; k < 6; ++k) coeff[k] += c[k] * q;
    for (int s = 0; s < JlSpecies::groups; ++s) patch.state[PdfPlan::flow + JlSpecies::components * s + j] = float(q);
    moles += q;
  }
  double h = t * coeff[4] / 5., cp = coeff[4];
  for (int k = 4; k > 0; --k) {
    h = (coeff[k - 1] / double(k) + h) * t;
    cp = coeff[k - 1] + cp * t;
  }
  const float enthalpy = float(gas * (h + coeff[5]));
  patch.state[5] = enthalpy;
  for (int s = 0; s < JlSpecies::groups; ++s) patch.state[PdfPlan::flow + JlSpecies::components * s + JlSpecies::count] = enthalpy;
  cp *= gas;
  const float gamma = float(cp / (cp - gas * moles));
  patch.sound = float(std::sqrt(gamma * (gas * moles) * t));
  patch.state[density] = float(double(patch.state[pressure]) / (gas * t * moles));
  check(std::isfinite(enthalpy) && patch.sound > 0.f && std::isfinite(patch.sound) &&
        patch.state[density] > 0.f && std::isfinite(patch.state[density]), "invalid inlet state");
}

void wall(Dictionary& dict, bool immersed) {
  const auto kind = dict.word("type");
  const bool hot = kind == "noslipisothermalwall";
  check(hot || kind == "noslipadiabaticwall", "unsupported wall law");
  dict.expect("selector.region", "all");
  dict.expect("species", "zerogradient");
  dict.expect("thermal", hot ? "isothermal" : "adiabatic");
  dict.expect("targetmarker", hot ? "-4" : "-5");
  check(dict.velocity() == 0.f, "moving wall");
  if (immersed) {
    check(!hot, "isothermal immersed wall");
    dict.expect("wallfunction.enabled", "false");
    dict.expect("wallfunction.dampingenabled", "false");
    dict.expect("wallfunction.targetcfl", "0");
    dict.expect("wallfunction.maxmultiplier", "1");
  } else {
    dict.expect("selector.side", "all");
    check(dict.pair("selector.markers") == (hot ? Values{-4, -40} : Values{-5, -50}),
          "unexpected wall selection");
    // The aligned reader creates only -5 physical walls. Empty -4
    // selectors are accepted only when explicitly optional.
    if (hot) {
      dict.expect("allowempty", "true");
      check(dict.fixed("t") > 0.f, "invalid wall temperature");
    }
  }
}

struct Patches {
  std::vector<CoastPatchFlow> flows;
  std::vector<Inlet> air;
  Inlet fuel;
  int outlet{}, outlet_marker{};
};

Patches read_patches(const std::filesystem::path& path, const ReactingModel& model,
                     const double* weight, const CoastFuel& feed) {
  auto in = tokens(path);
  Patches patches;
  std::set<int> labels;
  std::set<std::string> names;
  std::string key, name, brace;
  check((in >> key >> name >> brace) && key == "version" && name == "1" && brace == ";",
        "unsupported dictionary version");
  while (in >> key) {
    check(key == "patch" && (in >> name >> brace) && brace == "{" && names.insert(name).second,
          "invalid or repeated patch");
    Dictionary dict;
    dict.read(in);
    const auto enabled = dict.word("enabled");
    if (enabled == "false") continue;
    check(enabled == "true", "invalid patch switch");
    const auto kind = dict.word("kind");
    const auto source = dict.word("selector.source");
    const bool immersed = source == "ibmsurface";
    check(immersed || source == "externalboundary", "unsupported boundary source");
    // The supported physical selections have disjoint labels. Overlaps
    // are rejected before applying face values.
    number(dict.word("priority"));
    if (kind == "wall") {
      wall(dict, immersed);
      dict.finish();
      continue;
    }
    const int label = geometry_id(dict.word("selector.patchgeometry"));
    check(labels.insert(label).second, "duplicate geometry selection");
    dict.expect("selector.marker", "any");
    if (kind == "outlet") {
      patches.flows.push_back({name,kind,0.f});
      check(!immersed && !patches.outlet, "unsupported outlet selection");
      // The low-Mach case uses a zero-gradient outlet with a gauge
      // correction. It must retain its own marker through projection.
      patches.outlet_marker = model.compressible ? -6 : -2;
      dict.expect("type", model.compressible ? "legacypressureoutlet" : "zerogradientoutlet");
      dict.expect("targetmarker", std::to_string(patches.outlet_marker));
      dict.expect("selector.side", "east");
      dict.expect("selector.region", "all");
      check(dict.fixed("p") == float(model.reference_pressure), "outlet pressure differs from pressr");
      // Neither marker activates a flux outlet or a backflow reservoir.
      for (auto it = dict.data.begin(); it != dict.data.end();) {
        if (it->first.rfind("backflow.", 0) == 0) it = dict.data.erase(it);
        else ++it;
      }
      patches.outlet = label;
    } else {
      check(kind == "inlet", "unsupported patch kind");
      dict.expect("type", "massflowinlet");
      dict.expect("targetmarker", "-1");
      dict.expect("allowempty", "false");
      dict.expect("selector.side", immersed ? "all" : "west");
      dict.expect("selector.region", "cylinderring");
      dict.expect("selector.axis", "y");
      dict.expect("selector.axialcoordinate", "y");
      Inlet b;
      b.label = label;
      b.center = dict.pair("selector.center");
      b.radius = dict.pair("selector.radiusrange");
      b.axial = dict.pair("selector.axialrange");
      b.rate = dict.fixed("massflowrate");
      patches.flows.push_back({name,kind,b.rate});
      b.state[1] = dict.velocity();
      b.state[temp] = dict.fixed("t");
      b.state[pressure] = dict.fixed("p");
      check(b.rate > 0.f && b.state[1] > 0.f && b.state[temp] > 0.f && b.state[pressure] > 0.f &&
            b.radius[1] > b.radius[0] && b.axial[1] >= b.axial[0], "invalid inlet");
      composition(b, dict, immersed, model, weight, feed);
      if (immersed) {
        check(!patches.fuel.label && !patches.air.empty(), "expected air before one fuel patch");
        dict.expect("selector.patchinterfacemode", "planarowner");
        dict.expect("selector.patchnormalfromgeometry", "true");
        dict.expect("selector.patchmarkeroverride", "true");
        dict.expect("selector.normalaxis", "y");
        dict.expect("selector.normaldirection", "positive");
        const auto gate = number(dict.word("selector.minnormalalignment"));
        check(gate >= 0.f && gate <= 1.f, "invalid normal alignment");
        dict.expect("ibmmassflowflux", "true");
        dict.expect("areafractionmodel", "none");
        check(dict.take("u.model") == Words{"model", "wallnormalintofluid"}, "fuel velocity");
        patches.fuel = std::move(b);
      } else patches.air.push_back(std::move(b));
    }
    dict.finish();
  }
  check(!patches.air.empty() && patches.fuel.label && patches.outlet, "incomplete patch set");
  return patches;
}

float spacing(const Coords& xyz, int p, int h) {
  const float x = xyz[0][p + h] - xyz[0][p - h];
  const float y = xyz[1][p + h] - xyz[1][p - h];
  const float z = xyz[2][p + h] - xyz[2][p - h];
  return .5f * std::sqrt(x * x + y * y + z * z);
}

void select_cell(Inlet& inlet, const Coords& xyz, int p, int sz, int index) {
  const float area = spacing(xyz, p, 1) * spacing(xyz, p, sz);
  if (!(area > 0.f && std::isfinite(area)))
    throw std::runtime_error("COAST inlet has invalid area");
  inlet.capacity += inlet.state[density] * area;
  inlet.selected.push_back(index);
}

void allocate_boundary(CoastBlock& a, float cs0) {
  check(a.n > 0 && a.n <= INT32_MAX / 94 && cs0 > 0.f && std::isfinite(cs0), "invalid Vreman input");
  const int lo = -a.sy - a.sz;
  auto* offsets = a.arrays["nfo"].allocate<int>(94);
  for (int slot = 0; slot < 94; ++slot) offsets[slot] = slot * a.n;
  *a.arrays["nvt"].allocate<int>(1) = temp + 1;
  *a.arrays["nvp"].allocate<int>(1) = pressure + 1;
  *a.arrays["nvma"].allocate<int>(1) = 52;
  auto* cs = a.arrays["cs"].allocate<float>(a.n);
  a.arrays["cs"].shape = {4, 1, lo, lo + a.n - 1};
  std::fill_n(cs, a.n, 2.5f * (cs0 * cs0));
  a.arrays["inlet"].allocate<int>(a.n);
  for (auto key : {"inlet_rate", "inlet_temp", "inlet_pressure", "rtime"})
    a.arrays[key].allocate<float>(1);
  const int n[] = {a.nx + 4, a.ny + 4, a.nz + 4};
  const char* faces[] = {"fsth", "fnth", "fwst", "fest", "flft", "frht"};
  for (int side = 0; side < 6; ++side) {
    const int nj = n[(side / 2 + 1) % 3], nk = n[(side / 2 + 2) % 3];
    auto& array = a.arrays[faces[side]];
    array.allocate<float>(JlSpecies::patch * nj * nk);
    array.shape = {4, 3, 1, JlSpecies::patch, 1, nj, 1, nk};
  }
}

int select_patches(CoastBlock& a, const CoastMesh& mesh, Patches& patches) {
  const Coords xyz{a.f("x"), a.f("y"), a.f("z")};
  const std::array<float*, 3> normal{a.f("imbnormx"), a.f("imbnormy"), a.f("imbnormz")};
  auto* flag = a.i("imbflag");
  auto* real = a.f("imbflag_real");
  auto* mark = a.i("imbmark");
  auto* owner = a.i("inlet");
  auto* west = a.i("ibw");
  auto* east = a.i("ibe");
  const int label = patches.fuel.label;
  check(mesh.first[1] == 0 && mesh.global[1] == a.ny && mesh.patch.size() == std::size_t(a.n) &&
        mesh.cad[2].size() == std::size_t(a.nz + 4) * a.sy &&
        mesh.cad[3].size() == mesh.cad[2].size(), "incompatible patch and mesh layout");
  for (int p = 0; p < a.n; ++p) {
    if (mesh.patch[p] == label) {
      flag[p] = 1;
      real[p] = 1.f;
      normal[0][p] = normal[2][p] = 0.f;
      normal[1][p] = 1.f;
    } else if (mesh.patch[p] == -label) {
      flag[p] = 0;
      real[p] = 0.f;
    }
  }

  int outlets = 0;
  // West/east arrays are indexed by k then i. Use the first interior
  // center for the radius and the physical face for its projected area.
  for (int k = 2; k <= a.nz + 1; ++k)
    for (int i = 2; i <= a.nx + 1; ++i) {
      const int face = k - 1 + (a.nz + 4) * (i - 1);
      if (mesh.cad[3][face] == patches.outlet) {
        check(east[face] == -5, "unexpected outlet ownership");
        east[face] = patches.outlet_marker;
        ++outlets;
      }
      const int p = i + 2 * a.sy + k * a.sz;
      if (!flag[p] || !flag[p + a.sy]) continue;
      for (auto& inlet : patches.air) {
        if (mesh.cad[2][face] != inlet.label) continue;
        const float dx = xyz[0][p] - inlet.center[0], dz = xyz[2][p] - inlet.center[1];
        const float radius = std::sqrt(dx * dx + dz * dz);
        if (radius < inlet.radius[0] || radius > inlet.radius[1] ||
            xyz[1][p] < inlet.axial[0] || xyz[1][p] > inlet.axial[1]) continue;
        check(west[face] == -5, "unexpected inlet ownership");
        const int ghost = p - a.sy;
        select_cell(inlet, xyz, ghost, a.sz, face);
        west[face] = -1;
        flag[ghost] = mark[ghost] = 1;
        real[ghost] = 1.f;
      }
    }

  // Signed planar-owner labels already describe the annulus. A second
  // radial cut would discard labeled cells. Its normal is exactly +y.
  a.each([&](int p, int, int, int) {
    if (mesh.patch[p] != label || !flag[p]) return;
    if (flag[p - 1] && flag[p + 1] && flag[p - a.sy] && flag[p + a.sy] &&
        flag[p - a.sz] && flag[p + a.sz]) return;
    check(!flag[p - a.sy], "fuel owner lacks a solid backing face");
    select_cell(patches.fuel, xyz, p, a.sz, p);
    owner[p] = 1;
  });
  return outlets;
}

int global_count(const CoastBlock& a, int count) {
  int total{};
  check(MPI_Allreduce(&count, &total, 1, MPI_INT, MPI_SUM, a.comm) == MPI_SUCCESS,
        "patch count reduction");
  return total;
}

int impose_rate(const CoastBlock& a, Inlet& inlet) {
  const float capacity = a.sum(inlet.capacity);
  check(capacity > 0.f && std::isfinite(capacity), "empty or invalid inlet");
  inlet.speed = inlet.rate / capacity;
  check(inlet.speed > 0.f && std::isfinite(inlet.speed), "invalid mass flow speed");
  inlet.state[1] = inlet.speed;
  return global_count(a, int(inlet.selected.size()));
}

void sync_error(const CoastBlock& a, const std::exception_ptr& error) {
  if (a.minimum(error ? 0.f : 1.f) != 0.f) return;
  if (error) std::rethrow_exception(error);
  throw std::runtime_error("COAST boundary initialization failed on another rank");
}

}  // namespace

CoastBoundary read_coast_boundary(CoastBlock& a, const CoastMesh& mesh,
                                  const std::filesystem::path& config,
                                  const ReactingModel& model, float cs0,
                                  const CoastFuel& feed) {
  Patches patches;
  std::exception_ptr error;
  int outlets = 0;
  try {
    patches = read_patches(config, model, a.d("wm"), feed);
    if (patches.fuel.state[6+JlSpecies::h2]>0.f) {
      const float oxygen=patches.air.front().state[6+JlSpecies::o2];
      for (const auto& air : patches.air)
        check(oxygen>0.f && air.state[6+JlSpecies::o2]==oxygen,
              "a blended fuel needs a single oxidizer composition for Bilger Z");
      // The legacy F_C1, F_H1 and F_O2 metadata are all 0.1 for the paired
      // methane archive. Blends instead use their actual inlet atom moles.
      const auto* fuel=patches.fuel.state.data()+6;
      *a.f("f_c1")=fuel[JlSpecies::ch4];
      *a.f("f_h1")=4.f*fuel[JlSpecies::ch4]+2.f*fuel[JlSpecies::h2];
      *a.f("f_o2")=2.f*oxygen;
    }
    allocate_boundary(a, cs0);
    outlets = select_patches(a, mesh, patches);
  } catch (...) {
    error = std::current_exception();
  }
  sync_error(a, error);
  const auto count = float(patches.air.size());
  check(a.minimum(count) == a.maximum(count), "inconsistent patch counts");
  CoastBoundary bc;
  bc.flows=std::move(patches.flows);
  const auto& first = patches.air.front();
  bc.initial = first.state;
  const float speed = first.state[1];
  bc.reference_speed = std::sqrt(speed * speed);
  bc.initial[1] = 0.f;
  bc.sound_speed = first.sound;
  // COAST uses this reference length for linear residual scaling.
  const float scale = a.compressible ? bc.reference_speed + bc.sound_speed
                                     : std::max(bc.reference_speed, 1.e-6f);
  *a.f("rtime") = .00962f / scale;
  bc.outlet_faces = global_count(a, outlets);
  check(bc.outlet_faces > 0, "empty pressure outlet");
  auto* west = a.f("fwst");
  for (auto& inlet : patches.air) {
    bc.air_faces += impose_rate(a, inlet);
    bc.air_rate += inlet.rate;
    bc.oxygen_rate+=double(inlet.rate)*inlet.state[6+JlSpecies::o2];
    for (int index : inlet.selected)
      std::copy(inlet.state.begin(), inlet.state.end(), west + JlSpecies::patch * index);
  }
  check(bc.oxygen_rate>0. && std::isfinite(bc.oxygen_rate), "missing inlet oxygen");
  bc.fuel_cells = impose_rate(a, patches.fuel);
  bc.fuel = patches.fuel.state;
  bc.fuel_speed = patches.fuel.speed;
  *a.f("inlet_rate") = bc.fuel_rate = patches.fuel.rate;
  *a.f("inlet_temp") = bc.fuel[temp];
  *a.f("inlet_pressure") = bc.fuel[pressure];
  return bc;
}

void apply_coast_air_flux(CoastBlock& a) {
  if (a.compressible || a.routes) return;
  // The low-Mach archive prescribes the external inlet flux after
  // interpolation and after correction. The fixed patch table already
  // contains the imposed, area-normalized speed and mixture density.
  const auto* west = a.i("ibw");
  const auto* table = a.f("fwst");
  const int width = a.pdf.patch_width();
  const Coords xyz{a.f("x"), a.f("y"), a.f("z")};
  auto* gj = a.f("gj");
  for (int i = 2; i <= a.nx + 1; ++i)
    for (int k = 2; k <= a.nz + 1; ++k) {
      const int face = k - 1 + (a.nz + 4) * (i - 1);
      if (west[face] != -1) continue;
      const int ghost = i + a.sy + k * a.sz;
      const auto* state = table + width * face;
      gj[ghost + a.sy] = state[width - 1] * state[1] *
                         spacing(xyz, ghost, 1) * spacing(xyz, ghost, a.sz);
    }
}

void init_coast_flux(CoastBlock& a, const CoastBoundary& bc) {
  std::array<float*, 3> flux{};
  std::vector<unsigned char> open;
  std::exception_ptr error;
  try {
    const char* keys[] = {"gi", "gj", "gk"};
    for (int d = 0; d < 3; ++d) {
      auto& array = a.arrays[keys[d]];
      flux[d] = array.allocate<float>(a.n);
      const int lo = -a.sy - a.sz;
      array.shape = {4, 1, lo, lo + a.n - 1};
    }
    a.arrays.at("f").get<float>(6 * a.n);
    a.arrays.at("rho").get<float>(a.n);
    open.resize(a.n);
  } catch (...) {
    error = std::current_exception();
  }
  sync_error(a, error);
  const auto wall = predictor_boundary(a);
  wall.faces([&](int, int, int p, int q, int marker) {
    // A full-plane -2 selection can include solids. Only a fluid owner
    // exposes its restored ghost velocity to the initial mass flux.
    if (marker == -1 || marker == -6 || (marker == -2 && wall.fluid[p]))
      open[q] = !a.liquid || wall.fluid[p];
  });
  auto* f = a.f("f");
  float* velocity[] = {f, f + a.n, f + 2 * a.n};
  const auto* flag = a.i("imbflag");
  for (int p = 0; p < a.n; ++p)
    if (!flag[p] && !open[p])
      for (auto* component : velocity) component[p] = 0.f;
  for (auto* component : velocity) wall.edges(component);
  a.linear().exchange(velocity, 3, 2, 2);
  if (a.has("fbar")) std::copy_n(f, 6 * a.n, a.f("fbar"));
  const auto* rho = a.f("rho");
  if (a.has("rhobar")) std::copy_n(rho, a.n, a.f("rhobar"));

  // On the aligned mesh only the normal component of the vertex cross
  // product survives. Interpolate rho and velocity separately, then
  // apply the immersed mask. The stored flux belongs to the high cell.
  const Coords v{a.f("xv"), a.f("yv"), a.f("zv")};
  const auto geometry=flow_grid(a);
  const CorrectionGrid::Views initial{velocity[0],velocity[1],velocity[2]};
  const Coords weights{a.f("w1"), a.f("w2"), a.f("w3")};
  const int n[] = {a.nx, a.ny, a.nz}, stride[] = {1, a.sy, a.sz};
  for (int d = 0; d < 3; ++d) {
    const int j = (d + 1) % 3, k = (d + 2) % 3;
    const int h = stride[d], r = stride[j], s = stride[k];
    for (int z = 2; z <= n[k] + 1; ++z)
      for (int y = 2; y <= n[j] + 1; ++y)
        for (int i = 1; i <= n[d] + 1; ++i) {
          const int p = i * h + y * r + z * s, q = p + h;
          if ((!flag[p] || !flag[q]) && !open[p] && !open[q]) continue;
          if (a.routes) {
            flux[d][q]=geometry.predict(d,p,v,initial,initial,rho).mass;
            continue;
          }
          const float w = weights[d][p];
          const float den = w * rho[p] + (1.f - w) * rho[q];
          const float mass = den * (w * velocity[d][p] + (1.f - w) * velocity[d][q]);
          const float area = (v[j][p] - v[j][p - r]) * (v[k][p] - v[k][p - s]);
          flux[d][q] = mass * area;
        }
  }
  // The compressible archive retains the interpolated air flux.
  // Both archives prescribe the immersed fuel flux independently.
  apply_coast_air_flux(a);
  const auto* owner = a.i("inlet");
  a.each([&](int p, int, int, int) {
    if (owner[p] && !flag[p - a.sy])
      flux[1][p] = bc.fuel[density] * bc.fuel_speed *
                   spacing(wall.coordinate, p, 1) * spacing(wall.coordinate, p, a.sz);
  });
}

}  // namespace hundun::detail
