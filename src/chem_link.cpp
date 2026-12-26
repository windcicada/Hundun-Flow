// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_link_detail.hpp"

#ifdef HUNDUN_COAST_RUNTIME
#include "app_identity_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_records_detail.hpp"
#include <cstring>
#include <dlfcn.h>
#include <sstream>

namespace hundun::detail {
namespace {
using Path=std::filesystem::path;
void insist(bool condition,const std::string& reason) {
  if (!condition) throw std::runtime_error("linked mechanism: "+reason);
}

// The file records are packed, with no native C alignment between fields.
struct Packed {
  std::vector<char> buffer;
  std::size_t at{};
  Packed(RecordReader& stream,std::size_t bytes):buffer(bytes) {
    stream.read(buffer.data(),bytes);
  }
  template<class T> T get() {
    insist(sizeof(T)<=buffer.size()-at,"short table");
    T v;
    std::memcpy(&v,buffer.data()+at,sizeof(T));
    at+=sizeof(T);
    return v;
  }
  std::string name() {
    const auto word=get<std::array<char,16>>();
    return std::string(word.begin(),std::find(word.begin(),word.end(),' '));
  }
};

std::string digest(const Path& file) {
  std::ifstream input(file,std::ios::binary|std::ios::ate);
  const auto len=input.tellg();
  insist(len>0 && len<256*1024*1024,"invalid file "+file.string());
  std::vector<std::uint8_t> data(static_cast<std::size_t>(len));
  RuntimeSha256Digest sha{};
  insist(input.seekg(0).read(reinterpret_cast<char*>(data.data()),len) &&
         runtime_sha256_bytes({data.data(),data.size()},sha),"reading "+file.string());
  return sha.data();
}

void list(const Path& file,portable::GasIdentity& id) {
  std::ifstream input(file);
  std::vector<std::string>* part=nullptr;
  for (std::string line; std::getline(input,line);) {
    std::istringstream tokens(line.substr(0,line.find('!')));
    for (std::string x;tokens>>x;) {
      if (x=="ELEMENTS") part=&id.element_names;
      else if (x=="SPECIES") part=&id.species_names;
      else if (x=="END") {
        if (part==&id.species_names) return;
        part=nullptr;
      } else if (part) part->push_back(x);
    }
  }
  throw std::runtime_error("missing species list in "+file.string());
}
} // namespace

LinkGas::~LinkGas() {
  if (library_) dlclose(library_);
}

int LinkGas::index(const std::string& name) const {
  const auto& s=id_.species_names;
  auto it=std::find(s.begin(),s.end(),name);
  if (it==s.end()) throw std::runtime_error("missing gas species "+name);
  return int(it-s.begin());
}

void LinkGas::open(const Path& dir,const std::string& name,
                   const Path& library,const std::string& sha) {
  insist(id_.species_names.empty(),"phase already set");
  id_.phase=name;
  list(dir/"chemistry.d",id_);
  const auto n=id_.species_names.size();
  insist(n>1 && n<512 && !id_.element_names.empty(),"invalid dimensions");
  inert_=std::size_t(index("N2"));
  id_.thermodynamic_model="NASA7";
  id_.enthalpy_reference="formation-298.15K";
  read_thermal(dir);
  if (library.empty()) {
    id_.mechanism_sha256=digest(dir/"linkfile.d");
    read_link(dir);
  } else {
    insist(library.is_absolute() && !sha.empty() && digest(library)==sha,
           "external kinetic library identity");
    id_.mechanism_sha256=sha;
    library_=dlopen(library.c_str(),RTLD_LOCAL|RTLD_NOW);
    if (!library_) throw std::runtime_error(dlerror());
    using Names=const char*(*)();
    auto species=reinterpret_cast<Names>(dlsym(library_,"hf_species"));
    provider_=reinterpret_cast<Rates>(dlsym(library_,"hf_rates"));
    std::string order;
    for (const auto& s:id_.species_names) order+=(order.empty() ? "" : " ")+s;
    insist(provider_ && species && order==species(),"external mechanism species or entry");
  }
  case_input::Hash64 hash;
  hash.text(id_.mechanism_sha256);
  hash.text(digest(dir/"therm.d"));
  hash.text(digest(dir/"chemistry.d"));
  id_.composition_fingerprint=hash.finish();

  prepare_transport();
  c_.resize(n);potential_.resize(n);start_.resize(n);trial_.resize(n);
  formation_.resize(n);
  for (std::size_t j=0;j<n;++j) formation_[j]=molar_h(int(j),298.15f);
  mix_.resize(bodies_.size());
  tolerance_.assign(n,GasPhase::molar_tolerance);
  work_.resize(22+9*n+2*n*n);
  iw_.resize(30+n);
  element_sum_.resize(id_.element_names.size());
}

void LinkGas::read_link(const Path& dir) {
  RecordReader stream(dir/"linkfile.d");
  Packed header(stream,36);
  insist(header.name()=="3.6" && header.name()=="DOUBLE" && header.get<int>()==0,
         "expected a clean double precision link table");
  Packed meta(stream,100);
  const auto h=meta.get<std::array<int,23>>();
  const int ne=h[3],ns=h[4],nr=h[5],terms=h[6],maximum=h[7],params=h[12];
  const int reverse=h[13],fall=h[14],third=h[15];
  insist(ne==int(id_.element_names.size()) && ns==int(id_.species_names.size()) &&
         nr>0 && nr<100000 && terms==7 && maximum==10 && h[8]==3 && h[9]==5 &&
         h[10]==3 && params==109,"dimensions or format");
  for (int j=13;j<=15;++j) insist(h[j]>=0 && h[j]<=nr,"reaction subset");
  for (int j=16;j<=21;++j) insist(!h[j],"unsupported kinetic extension");
  Packed atoms(stream,24*ne);
  for (int i=0;i<ne;++i)
    insist(atoms.name()==id_.element_names[i] && atoms.get<double>()>0.,"atom table");
  Packed species(stream,(172+4*ne)*ns);
  equilibrium_.resize(ns);
  ratio_.resize(ns);
  for (int i=0;i<ns;++i) {
    insist(species.name()==id_.species_names[i],"incorrect ordering at "+id_.species_names[i]);
    for (int j=0;j<ne;++j)
      insist(species.get<int>()==int(id_.element_counts[i*ne+j]),"atom count "+id_.species_names[i]);
    insist(species.get<int>()==0 && species.get<int>()==0,"nongaseous or charged species");
    const auto weight=species.get<double>();
    insist(weight>0. && species.get<int>()==3,"molecular weight or polynomial ranges");
    ratio_[i]=id_.molecular_weights_kg_per_kmol[i]/weight;
    auto& row=equilibrium_[i];
    row.mid=species.get<std::array<double,3>>()[1];
    row.low=species.get<Curve>();
    row.high=species.get<Curve>();
  }

  Packed records(stream,(32+8*terms)*nr);
  rows_.resize(nr);
  const auto next_rate=[](Packed& table) {
    return Rate{table.get<double>(),table.get<double>(),table.get<double>()};
  };
  for (auto& row:rows_) {
    const int count=records.get<int>(),left=records.get<int>();
    row.reversible=count>0;
    row.fwd=next_rate(records);
    int used=0,reactants=0;
    std::vector<int> balance(ne);
    for (int j=0;j<terms;++j) {
      const int nu=records.get<int>(),k=records.get<int>()-1;
      if (!nu) continue;
      insist(k>=0 && k<ns && nu>=-4 && nu<=4,"invalid stoichiometry");
      ++used;
      if (nu<0) ++reactants;
      for (int b=0;b<ne;++b) balance[b]+=nu*int(id_.element_counts[k*ne+b]);
      row.degree+=nu;
      for (int r=0;r<std::abs(nu);++r) {
        int& order=nu<0 ? row.nf : row.nr;
        insist(order<4,"reaction order above four");
        (nu<0 ? row.left : row.right)[order++]=k;
      }
    }
    insist(used==std::abs(count) && reactants==left && row.nf && row.nr &&
           std::all_of(balance.begin(),balance.end(),[](int v){return !v;}),
           "stoichiometric or elemental mismatch");
  }
  if (reverse) {
    Packed table(stream,reverse*28);
    for (int i=0;i<reverse;++i) {
      auto& row=rows_.at(table.get<int>()-1);
      row.rev=next_rate(table);
      row.explicit_reverse=true;
      insist(row.reversible,"explicit reverse on a one-way step");
    }
  }
  if (fall) {
    Packed table(stream,fall*(12+8*params));
    for (int i=0;i<fall;++i) {
      auto& row=rows_.at(table.get<int>()-1);
      row.fall=table.get<int>();
      insist((row.fall==1 || row.fall==4) && table.get<int>()==0,
             "expected mixture Lindemann or Troe falloff");
      row.low=next_rate(table);
      row.broad=table.get<std::array<double,4>>();
      table.at+=8*(params-7);
    }
  }
  if (third) {
    Packed table(stream,third*(8+12*maximum));
    for (int i=0;i<third;++i) {
      auto& row=rows_.at(table.get<int>()-1);
      const int count=table.get<int>();
      insist(count>=0 && count<=maximum,"invalid efficiency list");
      Body body;
      for (int j=0;j<maximum;++j) {
        const int k=table.get<int>()-1;
        const double factor=table.get<double>();
        if (j>=count) continue;
        insist(k>=0 && k<ns && factor>=0.,"invalid collider");
        body.emplace_back(k,factor-1.);
      }
      auto it=std::find(bodies_.begin(),bodies_.end(),body);
      row.body=int(it-bodies_.begin());
      if (it==bodies_.end()) bodies_.push_back(std::move(body));
    }
  }
  for (const auto& row:rows_) insist(!row.fall || row.body>=0,"missing falloff collider");
  stream.finish();
}

} // namespace hundun::detail
#endif
