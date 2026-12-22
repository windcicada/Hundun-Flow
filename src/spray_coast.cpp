// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "spray_coast_detail.hpp"

#include <cctype>
#include <fstream>
#include <locale>
#include <map>
#include <sstream>

namespace hundun::detail {
namespace {
using Path = std::filesystem::path;
using Controls = std::map<std::string,std::string>;
constexpr int kRingPoints = 1000;

void require(bool ok, const std::string& reason) {
  if (!ok) throw std::runtime_error("COAST spray mapping: " + reason);
}

template<class T>
T value(const Controls& controls, const std::string& key) {
  auto it = controls.find(key);
  require(it != controls.end(), "missing " + key);
  std::string text = it->second;
  std::replace(text.begin(),text.end(),'d','e');
  std::istringstream input(text);
  input.imbue(std::locale::classic());
  T x{};
  require((input >> x) && (input >> std::ws).eof() && std::isfinite(x) && x > 0,
          "invalid " + key);
  return x;
}

// The native deck is a namelist followed by an ordered injection block.
// This reader accepts the explicit controls of the paired spray restart.
Controls read_controls(std::istream& input) {
  std::string line;
  Controls controls;
  bool started=false, finished=false;
  while (std::getline(input,line)) {
    line = line.substr(0,line.find('!'));
    std::string compact;
    for (unsigned char c : line) if (!std::isspace(c)) compact += char(std::tolower(c));
    if (compact.empty()) continue;
    if (!started) {
      require(compact == "&spray_control", "expected spray_control");
      started=true;
      continue;
    }
    if (compact == "/") {
      finished=true;
      break;
    }
    std::istringstream items(compact);
    while (std::getline(items,line,',')) {
      const auto p = line.find('=');
      require(p != std::string::npos && p != 0 && p+1 < line.size() &&
              controls.emplace(line.substr(0,p),line.substr(p+1)).second,
              "invalid spray_control entry");
    }
  }
  require(finished, "unfinished spray_control");
  for (auto key : {"spray","spray_fixed_injection_source","read_spray_pdf","write_spray_pdf",
                   "reflective_boundary","mass_coup","mom_coup","vaporize","stochavapo",
                   "breakup","stochabreak"}) {
    require(controls[key] == ".true.",std::string("required switch: ")+key);
  }
  require(controls["spray_liquid_fuel"] == "'kerosene'", "expected kerosene liquid");
  return controls;
}

template<class... Args>
void row(std::istream& file, Args&... fields) {
  std::string line;
  while (std::getline(file,line)) {
    line = line.substr(0,line.find('!'));
    if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
    std::istringstream input(line);
    input.imbue(std::locale::classic());
    require((input >> ... >> fields) && (input >> std::ws).eof(), "injection record");
    return;
  }
  throw std::runtime_error("COAST spray: missing injection record");
}

void read_points(const Path& root, CoastSprayPlan& plan) {
  plan.ring.resize(kRingPoints);
  for (int r=0; r<plan.ranks; ++r) {
    auto path = root/"injector"/("inject."+std::to_string(r+1000).substr(1));
    if (!std::filesystem::exists(path)) continue;
    std::ifstream file(path);
    file.imbue(std::locale::classic());
    std::string flag;
    std::array<float,3> center;
    float radius;
    row(file,flag);
    row(file,center[0],center[1],center[2],radius);
    require(flag == "T" && center == plan.center_m && radius == plan.radius_m,
            "injector geometry " + path.string());
    while (file >> std::ws && !file.eof()) {
      int id;
      CoastInjectionPoint pt;
      auto& p = pt.position_m;
      require((file >> id >> pt.cell >> pt.rank >> p[0] >> p[1] >> p[2]) &&
              id>=1 && id<=kRingPoints && pt.cell>0 && pt.rank==r &&
              plan.ring[id-1].rank<0 && std::isfinite(p[0]) && std::isfinite(p[1]) &&
              std::isfinite(p[2]), "invalid injector ownership " + path.string());
      plan.ring[id-1]=pt;
    }
    require(file.eof() && !file.bad(), "injector read error");
  }
  for (const auto& p : plan.ring) require(p.rank>=0, "unassigned injection point");
}
}  // namespace

CoastSprayPlan read_coast_spray_plan(const Path& root, int ranks) {
  require(ranks>0 && ranks<=1000, "number of partitions");
  std::ifstream file(root/"spray.d");
  const auto c = read_controls(file);
  CoastSprayPlan p;
  p.ranks=ranks;
  p.relaxation_s=value<float>(c,"spray_source_relaxation_time");
  p.c0=value<float>(c,"c0");
  p.cv=value<float>(c,"cv");
  p.csb=value<float>(c,"csb");
  p.initial_slots=value<int>(c,"spray_max_particles");
  p.work=value<int>(c,"spray_work_capacity");
  p.packet=value<int>(c,"spray_cross_packet");
  p.max_added=value<int>(c,"spray_max_added");
  int count;
  std::string tag, ring, hollow, archived;
  row(file,tag);
  row(file,ring);
  row(file,hollow);
  row(file,count);
  row(file,p.diameter_classes);
  row(file,p.multiplicity);
  row(file,p.shape,p.smd_m);
  row(file,archived);
  require(tag=="TCR_MULTI_INJECT" && ring=="true" && hollow=="true" && count==1 &&
          archived=="true", "single archived hollow ring expected");
  row(file,p.temperature_k);
  row(file,p.center_m[0],p.center_m[1],p.center_m[2]);
  row(file,p.radius_m);
  row(file,p.axis[0],p.axis[1],p.axis[2]);
  row(file,p.deflection_rad,p.spread_rad);
  row(file,p.rate_kg_s);
  row(file,p.speed_m_s);
  p.smd_m*=1.e-6f;
  constexpr float rad = 3.14159265358979323846f/180.f;
  p.deflection_rad*=rad;
  p.spread_rad*=rad;
  require(p.diameter_classes>0 && p.multiplicity>0 && p.smd_m>0 && p.shape>0 &&
          p.temperature_k>0 && p.radius_m>0 && p.speed_m_s>0 && p.rate_kg_s>0 &&
          p.spread_rad>=0 && std::hypot(p.axis[0],p.axis[1],p.axis[2])>0,
          "invalid injection state");
  read_points(root,p);
  return p;
}

void map_coast_spray(const CoastRestartLayout& layout, const CoastKerosene& gas,
                     const CoastSprayPlan& plan, const CoastSprayState& state,
                     CoastSprayMap& map) {
  const auto& h = state.history;
  const auto& pdf = gas.plan();
  require(h.rank>=0 && h.rank<plan.ranks && h.initialized && h.fixed_injection &&
          h.injection_kg_s==plan.rate_kg_s && h.relaxation_s==plan.relaxation_s,
          "saved source controls differ from input");
  require(pdf.names==layout.species && pdf.fields==layout.fields,"gas slot order");
  const auto full = layout.cells();
  const int nx=layout.owned[0]+2, ny=layout.owned[1]+2, nz=layout.owned[2]+2;
  const auto cells = std::size_t(nx)*ny*nz;
  require(state.heat_w.size()==cells && state.mass_kg_s.size()==cells &&
          state.force_n[0].size()==cells && state.force_n[1].size()==cells &&
          state.force_n[2].size()==cells && h.dfdv.size()==full &&
          state.offsets.size()==cells+2 && state.index.size()==state.part.size() &&
          state.cell.size()==state.part.size(),"source or droplet dimensions");
  for (const auto& p : plan.ring) if (p.rank==h.rank) {
    const int i=(p.cell-1)%nx, j=((p.cell-1)/nx)%ny, k=(p.cell-1)/(nx*ny);
    require(i>0 && i<nx-1 && j>0 && j<ny-1 && k>0 && k<nz-1,"non-owned injector cell");
  }
  map.vapor_slots.resize(pdf.groups);
  for (int field=0; field<pdf.groups; ++field)
    map.vapor_slots[field]=PdfPlan::flow+field*pdf.components+gas.vapor();
  map.drops.clear();
  map.sources.clear();
  map.represented=0;
  map.evaporation_kg_s=0;
  const double weight=gas.weight()[gas.vapor()];
  // Native screen sums the represented count independently of the cell list.
  for (const auto& p : state.part) if (p[3]>0 && p[4]>0) map.represented+=p[4];
  for (int k=1; k<nz-1; ++k) for (int j=1; j<ny-1; ++j) for (int i=1; i<nx-1; ++i) {
    const auto u=std::size_t(i+nx*(j+ny*k));
    const auto v=std::size_t(i+1+(nx+2)*(j+1+(ny+2)*(k+1)));
    const auto begin=state.offsets[u], end=state.offsets[u+1];
    if (!(begin>0 && end>=begin && std::size_t(end-1)<=state.index.size()))
      throw std::runtime_error("COAST spray: invalid cell list");
    for (int a=begin-1; a<end-1; ++a) {
      const int id=state.index[a];
      if (id<=0 || std::size_t(id)>state.part.size() || state.cell[id-1]!=int(u+1))
        throw std::runtime_error("COAST spray: wrong particle owner");
      const auto slot=std::size_t(id-1);
      const auto& p=state.part[slot];
      if (p[3]>0 && p[4]>0) map.drops.push_back({slot,v,p[3]*1.e-6});
    }
    const float rate=-state.mass_kg_s[u];
    const auto& f=state.force_n;
    map.evaporation_kg_s+=rate;
    // Relaxation can leave a source in a cell after the last drop left.
    if (rate!=0 || state.heat_w[u]!=0 || f[0][u]!=0 || f[1][u]!=0 ||
        f[2][u]!=0 || h.dfdv[v]!=0)
      map.sources.push_back({v,rate,rate/weight,state.heat_w[u],
                            {f[0][u],f[1][u],f[2][u]},h.dfdv[v]});
  }
}

}  // namespace hundun::detail
