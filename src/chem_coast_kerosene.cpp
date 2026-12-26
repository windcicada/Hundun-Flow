// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_coast_kerosene_detail.hpp"

#include <algorithm>
#include <fstream>
#include <locale>
#include <sstream>
#include <string_view>

namespace hundun::detail {
namespace {
using Path = std::filesystem::path;
constexpr std::array<std::string_view, 7> kNames{
    "H2", "H2O", "CO", "CO2", "O2", "N2", "C12H23"};
constexpr std::array<char, 4> kElements{'O', 'H', 'C', 'N'};
constexpr double kMass[] = {15.9994f, 1.00797f, 12.0112f, 14.0067f};
constexpr int kAtoms[][4] = {{0,2,0,0}, {1,2,0,0}, {1,0,1,0}, {2,0,1,0},
                             {2,0,0,0}, {0,0,0,2}, {0,23,12,0}};

void require(bool ok, const char* reason) {
  if (!ok) throw std::runtime_error(std::string("COAST kerosene: ") + reason);
}

std::vector<std::string> read_names(const Path& path) {
  std::ifstream file(path);
  std::string line, word;
  std::ostringstream text;
  while (std::getline(file,line)) text << line.substr(0,line.find('!')) << ' ';
  std::istringstream tokens(text.str());
  for (const auto* key : {"kerosene","ELEMENTS","O","H","C","N","END","SPECIES"})
    require((tokens >> word) && word == key, "unexpected fuel or element table");
  std::vector<std::string> names(kNames.size());
  for (auto& name : names) require(bool(tokens >> name), "incomplete species");
  for (const auto* key : {"END","REACTIONS","END"})
    require((tokens >> word) && word == key, "expected built-in reaction law");
  require(!(tokens >> word), "extra chemistry records");
  return names;
}

double number(std::string field) {
  for (auto& c : field) if (c == 'D' || c == 'd') c = 'E';
  std::istringstream stream(field);
  stream.imbue(std::locale::classic());
  double x;
  require((stream >> x) && std::isfinite(x) && (stream >> std::ws).eof(),
          "invalid thermodynamic coefficient");
  return x;
}

double molecular_weight(const std::string& line, std::size_t species) {
  double counts[4]{};
  for (std::size_t i=24; i<44; i+=5) {
    if (line.compare(i,5,"     ") == 0) continue;
    const double n = number(line.substr(i+2,3));
    if (n == 0) continue;
    auto it = std::find(kElements.begin(),kElements.end(),line[i]);
    require(it != kElements.end() && line[i+1] == ' ', "unexpected element");
    const auto j = std::size_t(it-kElements.begin());
    require(counts[j] == 0, "repeated element");
    counts[j] = n;
  }
  double mass = 0.;
  for (std::size_t j=0; j<4; ++j) {
    require(counts[j] == kAtoms[species][j], "incorrect elemental formula");
    mass += counts[j]*kMass[j];
  }
  return mass;
}
}  // namespace

CoastKerosene::CoastKerosene(const Path& directory, int fields,
                             const std::vector<std::string>& order) {
  auto names = read_names(directory/"chemistry.d");
  const std::vector<std::string> phase(kNames.begin(),kNames.end());
  plan_.bind(phase,fields,names);
  if (!order.empty()) plan_.bind(phase,fields,order);
  vapor_ = int(std::find(plan_.names.begin(),plan_.names.end(),"C12H23")-plan_.names.begin());

  std::ifstream file(directory/"therm.d");
  std::array<bool, 7> seen{};
  std::size_t count = 0;
  std::string line;
  // Match the first occurrence, as in the per-species native JANAF search.
  // Some source tables contain further entries for the same species.
  while (count < kNames.size() && std::getline(file,line)) {
    auto it = std::find(kNames.begin(),kNames.end(),line.substr(0,line.find(' ')));
    if (it == kNames.end()) continue;
    const auto k = std::size_t(it-kNames.begin());
    const auto i = std::size_t(plan_.inverse[k]);
    if (seen[i]) continue;
    require(line.size() >= 73 && line[44] == 'G', "expected gaseous NASA7 data");
    weight_[i] = molecular_weight(line,k);
    auto& row = table_[i];
    row.split = number(line.substr(65,8));
    const double lo=number(line.substr(45,10)), hi=number(line.substr(55,10));
    require(row.split == 1000. && lo>0. && lo<row.split && hi>row.split,
            "four-step temperature split");
    lower_=std::max(lower_,lo);
    upper_=count ? std::min(upper_,hi) : hi;
    for (std::size_t j=0; j<14; ++j) {
      if (j%5 == 0) require(bool(std::getline(file,line)), "short NASA7 record");
      const auto x = number(line.substr((j%5)*15,15));
      if (j%7 == 6) (j<7 ? high_entropy_ : low_entropy_)[i] = x;
      else (j<7 ? row.high : row.low)[j%7] = x;
    }
    constexpr double t = 298.15f;
    double h = t*row.low[4]/5;
    for (int n=4; n>0; --n) h = (row.low[n-1]/n+h)*t;
    formation_[i] = (h+row.low[5])*kGas;
    require(std::isfinite(formation_[i]), "invalid formation enthalpy");
    seen[i] = true;
    ++count;
  }
  require(count == kNames.size(), "missing gas thermodynamics");
}

bool CoastKerosene::prepare(double t, double rho, const Tuple& moles,
                            CoastKeroseneRates& interval) const noexcept {
  if (!(t>0 && rho>0 && std::isfinite(t) && std::isfinite(rho))) return false;
  CoastKeroseneRates candidate;
  candidate.density_ = rho;
  Tuple q{}, gibbs{};
  const double t2=t*t, t3=t*t2, t4=t2*t2, log_t=std::log(t);
  for (std::size_t k=0; k<q.size(); ++k) {
    const auto i = plan_.inverse[k];
    candidate.order_[k] = i;
    q[k] = moles[i];
    const auto& row = table_[i];
    const auto& a = t>row.split ? row.high : row.low;
    const double entropy = (t>row.split ? high_entropy_ : low_entropy_)[i];
    const double h = a[0]+.5*a[1]*t+a[2]*t2/3.+.25*a[3]*t3+.2*a[4]*t4+a[5]/t;
    gibbs[k] = h-a[0]*log_t-a[1]*t-.5*a[2]*t2-a[3]*t3/3.-.25*a[4]*t4-entropy;
  }
  if (!candidate.kernel_.prepare(t,kGas,weight_[vapor_],q,gibbs)) return false;
  interval = candidate;
  return true;
}

bool CoastKeroseneRates::evaluate(const Tuple& moles, Tuple& rates) const noexcept {
  Tuple q{}, w{};
  for (std::size_t i=0; i<q.size(); ++i) q[i] = moles[order_[i]];
  if (!kernel_.evaluate(density_,q,w)) return false;
  for (std::size_t i=0; i<q.size(); ++i) rates[order_[i]] = w[i];
  return true;
}

}  // namespace hundun::detail
