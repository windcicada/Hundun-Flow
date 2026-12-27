// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "chem_coast_detail.hpp"

#include "io_coast_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "pdf_reaction_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace hundun::detail {

#ifdef HUNDUN_CUDA_RUNNER
// The resident reactor consumes the physical model and error weights only.
static constexpr JlVode::Entry host_solver=nullptr;
#else
extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;
static constexpr JlVode::Entry host_solver=dvode_;
#endif

namespace {

using Path = std::filesystem::path;
constexpr const char* elements[] = {"C","H","O","N"};
constexpr auto& species = JlSpecies::names;
constexpr int atoms[7][4] = {
    {1,4,0,0},{0,0,2,0},{1,0,2,0},{1,0,1,0},{0,2,1,0},{0,2,0,0},{0,0,0,2}};

// Bare real literals in the source are rounded before promotion to double.
constexpr double masses[] = {12.0112f,1.00797f,15.9994f,14.0067f};

void require(bool valid, const char* message) {
  if (!valid) throw std::runtime_error(message);
}

// As in the input deck, chemistry.d identifies the elements and species.
// The kinetic constants and reaction orders come from the linked mechanism.
void check_names(const Path& path) {
  std::ifstream input(path);
  std::string line, word;
  std::ostringstream text;
  while (std::getline(input,line)) text << line.substr(0,line.find('!')) << ' ';
  std::istringstream words(text.str());
  auto expect = [&](const char* name) {
    require((words >> word) && word==name,"chemistry.d: JL4 species or element order");
  };
  expect("ELEMENTS");
  for (auto e : elements) expect(e);
  expect("END");
  expect("SPECIES");
  for (auto s : species) expect(s);
  expect("END");
  expect("REACTIONS");
}

// Fortran sequential records use native little-endian four-byte markers.
// Consume the exact payload before accepting the trailing marker.
class Link {
  std::ifstream file;
  std::int32_t size{}, remaining{};

  template<class T> T read() {
    T value{};
    file.read(reinterpret_cast<char*>(&value),sizeof value);
    require(bool(file),"linkfile.d: incomplete record");
    return value;
  }

 public:
  explicit Link(const Path& path) : file(path,std::ios::binary) {
    static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
    require(bool(file),"linkfile.d: cannot open mechanism");
  }
  void begin(std::int32_t bytes) {
    size=remaining=bytes;
    require(read<std::int32_t>()==size,"linkfile.d: record size or byte order");
  }
  void end() {
    require(remaining==0 && read<std::int32_t>()==size,"linkfile.d: record trailer");
  }
  void finish() {
    end();
    require(file.peek()==std::char_traits<char>::eof() && file.eof(),"linkfile.d: trailing records");
  }
  template<class T> T take() {
    remaining-=int(sizeof(T));
    require(remaining>=0,"linkfile.d: record overrun");
    return read<T>();
  }
  void match(int value) {
    require(take<std::int32_t>()==value,"linkfile.d: incompatible JL4 mechanism");
  }
  void name(const std::string& expected) {
    auto field=take<std::array<char,16>>();
    require(std::string(field.data(),field.size())==expected+std::string(16-expected.size(),' '),
            "linkfile.d: name or format mismatch");
  }
  double number() {
    const auto value=take<double>();
    require(std::isfinite(value),"linkfile.d: non-finite coefficient");
    return value;
  }
};

void read_species(Link& link, JlMechanism& m) {
  link.begin(36);
  link.name("3.6");
  link.name("DOUBLE");
  link.match(0);
  link.end();

  link.begin(100);
  for (int x : {166,262,11,4,7,5,7,10,3,5,3,2,109,0,0,0,0,0,0,0,3,3,10})
    link.match(x);
  require(link.number()==double(.001f),"linkfile.d: unsupported perturbation");
  link.end();

  link.begin(96);
  double atomic[4]{};
  for (int j=0;j<4;++j) {
    link.name(elements[j]);
    atomic[j]=link.number();
    require(atomic[j]>0,"linkfile.d: atomic weight");
  }
  link.end();

  link.begin(1316);
  for (int i=0;i<7;++i) {
    auto& row=m.species[i];
    link.name(species[i]);
    double weight=0;
    for (int j=0;j<4;++j) {
      link.match(atoms[i][j]);
      weight+=atoms[i][j]*atomic[j];
    }
    link.match(0);  // charge
    link.match(0);  // gas
    row.weight=link.number();
    require(row.weight==weight,"linkfile.d: kinetic molecular weight");
    link.match(3);
    const double lower=link.number();
    row.split=link.number();
    const double upper=link.number();
    require(lower>0 && lower<row.split && row.split<upper,"linkfile.d: temperature range");
    for (auto& c : row.low) c=link.number();
    for (auto& c : row.high) c=link.number();
  }
  link.end();
}

// The rate kernel implements a fixed JL4 topology. Reject a different
// reaction, reversibility, stoichiometry or FORD exponent before using it.
void read_reactions(Link& link, JlMechanism& m) {
  constexpr int count[] = {-4,-4,-3,-5,4};
  constexpr int reactants[] = {2,2,2,3,2};
  constexpr int index[5][7] = {
      {1,2,0,4,6},{1,5,0,4,6},{6,2,0,5},{5,2,6,6,2},{4,5,0,3,6}};
  constexpr int integer[5][7] = {{},{-1,-1,0,1,3},{},{},{-1,-1,0,1,1}};
  link.begin(440);
  for (int i=0;i<5;++i) {
    link.match(count[i]);
    link.match(reactants[i]);
    auto& r=m.reaction[i];
    r.a=link.number();
    r.b=link.number();
    r.ta=link.number();
    require(r.a>0,"linkfile.d: Arrhenius prefactor");
    for (int j=0;j<7;++j) {
      link.match(integer[i][j]);
      link.match(index[i][j]);
    }
  }
  link.end();

  constexpr int reaction[] = {1,3,4};
  constexpr double real[3][7] = {{-1,-.5,0,1,2},{-1,-.5,0,1},{-1,-1,-1,2,1.5}};
  link.begin(180);
  for (int i=0;i<3;++i) {
    link.match(reaction[i]);
    for (auto x : real[i])
      require(link.number()==x,"linkfile.d: fractional stoichiometry");
  }
  link.end();

  constexpr int keys[3][10] = {{-1,-2,4,6},{-6,-2,5},{-5,-2,-6,6,2}};
  constexpr double orders[3][10] = {{.5,1.25,1,2},{.25,1.5,1},{1,1,-.75,2,1.5}};
  link.begin(372);
  for (int i=0;i<3;++i) {
    link.match(reaction[i]);
    for (int j=0;j<10;++j) {
      link.match(keys[i][j]);
      require(link.number()==orders[i][j],"linkfile.d: reaction order");
    }
  }
  link.finish();
}

double number(std::string token) {
  for (auto& c : token) if (c=='D' || c=='d') c='E';
  std::istringstream in(token);
  in.imbue(std::locale::classic());
  double value{};
  require((in >> value) && std::isfinite(value) && (in >> std::ws).eof(),
          "therm.d: invalid number");
  return value;
}

double molecular_weight(const std::string& line, int i) {
  std::array<int,4> formula{};
  for (int k=0;k<4;++k) {
    const auto entry=line.substr(24+5*k,5);
    if (entry=="     ") continue;
    int j=0;
    while (j<4 && entry.substr(0,2)!=std::string(elements[j])+" ") ++j;
    require(j<4 && !formula[j] && number(entry.substr(2))==atoms[i][j] && atoms[i][j]>0,
            "therm.d: unsupported elemental composition");
    formula[j]=atoms[i][j];
  }
  double weight=0;
  for (int j=0;j<4;++j) {
    require(formula[j]==atoms[i][j],"therm.d: incomplete formula");
    weight+=formula[j]*masses[j];
  }
  return weight;
}

// Each species occupies a header and 5+5+4 fixed-width NASA7 entries.
// JANAF stores the high-temperature set first, opposite to the link records.
void read_thermo(const Path& path, ReactingModel& model, bool acoustic_outlet) {
  std::ifstream input(path);
  auto& m=model.reactor.mechanism;
  auto& table=model.thermal;
  table.minimum_temperature=273.15f;
  double common_low=200., nitrogen_low=0.;
  table.gas_constant=8314.3f;
  std::array<bool,7> found{};
  std::string line;
  while (std::getline(input,line)) {
    auto name=line.substr(0,line.find(' '));
    int i=0;
    while (i<7 && name!=species[i]) ++i;
    if (i==7) continue;
    require(!found[i] && line.size()>=73 && line[44]=='G',"therm.d: species record");
    found[i]=true;
    auto& row=table.table[i];
    row.split=number(line.substr(65,8));
    const double lower=number(line.substr(45,10));
    if (i==JlSpecies::n2) nitrogen_low=lower;
    else common_low=std::max(common_low,lower);
    require(lower<row.split && row.split<number(line.substr(55,10)),
            "therm.d: temperature range");
    m.weight[i]=molecular_weight(line,i);
    const auto& kinetic=m.species[i];
    require(std::abs(kinetic.weight-m.weight[i])<=1.e-5*kinetic.weight &&
            row.split==kinetic.split,"therm.d: molecular weight or temperature mismatch");
    for (int j=0;j<14;++j) {
      if (j%5==0) require(bool(std::getline(input,line)),"therm.d: truncated polynomial");
      const auto x=number(line.substr(15*(j%5),15));
      const int k=j%7;
      require(x==(j<7 ? kinetic.high : kinetic.low)[k],"therm.d: inconsistent NASA7 data");
      if (k<6) (j<7 ? row.high : row.low)[k]=x;
    }

    constexpr double t=298.15f;
    const auto& c=t>row.split ? row.high : row.low;
    double h=t*c[4]/5.;
    for (int k=4;k>0;--k) h=(c[k-1]/k+h)*t;
    model.reactor.formation[i]=table.gas_constant*(h+c[5]);
    require(std::isfinite(model.reactor.formation[i]),"therm.d: formation enthalpy");
  }
  require(input.eof() && std::all_of(found.begin(),found.end(),[](bool x){return x;}),
          "therm.d: missing species");
  if (acoustic_outlet) {
    // Keep the existing JL4 inlet convention up to the old recovery edge.
    // Extend only N2 below that edge. The other species use their own
    // low-temperature polynomials, never below their common lower bound.
    const double edge=std::min(table.minimum_temperature,nitrogen_low);
    require(nitrogen_low>0. && nitrogen_low<=300. && common_low<=table.minimum_temperature,
            "therm.d: unsupported cold range for the mean pressure outlet");
    if (common_low<edge)
      require(table.cold.set(table.table,JlSpecies::n2,edge),
              "therm.d: invalid nitrogen heat capacity");
    table.minimum_temperature=common_low;
    table.table_only=true;
  }
}

}  // namespace

bool read_coast_chemistry(CoastBlock& a, ReactingModel& model,
                          const Path& fuel, float pressure, comb::PdfMath math) {
  try {
    require(std::isfinite(pressure) && pressure>0,"reference pressure");
    check_names(fuel/"chemistry.d");
    ReactingModel result{};
    auto& m=result.reactor.mechanism;
    Link link(fuel/"linkfile.d");
    read_species(link,m);
    read_reactions(link,m);
    read_thermo(fuel/"therm.d",result,a.aligned_gas());
    result.reference_pressure=pressure;
    result.reactor.dt=a.dt;
    result.solver={host_solver,1.e-8,{},5000};
    result.solver.absolute.fill(1.e-14);
    result.mixing=comb::Iem{*a.f("pdf_mix_cd_value")}.transport(math);
    result.epsilon=*a.f("uround");
    require(result.mixing.supported() && result.epsilon>0 && std::isfinite(result.epsilon),
            "IEM or machine precision");
    // The eighth scalar is signed enthalpy. Only species have weights.
    std::copy_n(m.weight.begin(),7,a.arrays["wm"].allocate<double>(8));
    std::copy_n(result.reactor.formation.begin(),7,a.arrays["enth_fg"].allocate<double>(8));
    model=result;
    return true;
  } catch (const std::exception& error) {
    if (!a.rank) std::fprintf(stderr,"COAST JL4: %s\n",error.what());
    return false;
  }
}

}  // namespace hundun::detail
#endif
