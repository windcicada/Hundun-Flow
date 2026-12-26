// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_archive_detail.hpp"
#include "io_records_detail.hpp"
#include "pdf_shared_detail.hpp"

#include <cctype>
#include <cstring>

namespace hundun::detail {
namespace {
void check(bool ok,const char* what) {
  if (!ok) throw std::runtime_error(std::string("LES restart: ")+what);
}

std::string trim(const char* text,int width) {
  while (width>0 && text[width-1]==' ') --width;
  return std::string(text,width);
}

void reference(CoastBlock& a,const CoastCase& input,RecordReader& record) {
  char tag[16],mechanism[64],id[64],progress[32],mixture[32];
  int ns{},nf{},np{},nr{},first{};
  double start{},diameter{};
  record.read({{tag,16},{mechanism,64},{id,64},{&ns,4},{&nf,4},{&np,4},{&nr,4},
               {&first,4},{&start,8},{&diameter,8},{progress,32},{mixture,32}});
  auto name=trim(mechanism,64),active=input.mechanism;
  for (auto* word:{&name,&active})
    for (auto& c:*word) c=char(std::tolower(static_cast<unsigned char>(c)));
  check(ns==a.pdf.species && nf==a.pdf.fields && np==20 && nr==0 &&
        first==input.shared.first && start>=0 && diameter>0 && name==active &&
        !trim(tag,16).empty() && !trim(id,64).empty() &&
        trim(progress,32)=="stoichiometric_two_stream" &&
        trim(mixture,32)=="element_linear_two_stream","two-stream definition");
  std::vector<char> labels((ns+4)*16);
  record.read(labels.data(),labels.size());
  for (int k=0;k<ns;++k)
    check(trim(labels.data()+k*16,16)==a.pdf.names[k],"species order");
  const auto columns=std::size_t(ns)*sizeof(double);
  auto* ref=a.arrays["two_stream"].allocate<double>(6*ns+5);
  a.saved.emplace_back("two_stream");
  record.read({{ref,3*columns+16},{nullptr,std::size_t(3*np+2)*8},{ref+6*ns+4,8}});
  record.read({{ref+3*ns+2,3*columns},{nullptr,32}});
  ref[6*ns+2]=a.shared->phase.index(trim(labels.data()+16*ns,16));
  ref[6*ns+3]=a.shared->phase.index(trim(labels.data()+16*(ns+1),16));
  int flag{},refine{},interval{};
  float dt{};
  record.read({{&first,4},{&dt,4},{&interval,4},{&refine,4},{&flag,4}});
  const auto& run=input.shared;
  check(first==run.first && dt==run.dt && refine==run.refine && flag==int(run.tcr) &&
        interval==run.snapshot,"research sampling clock");
}

float* field(CoastBlock& a,const char* key,int width=1) {
  a.saved.emplace_back(key);
  return a.arrays[key].allocate<float>(std::size_t(width)*a.n);
}

void roots(CoastBlock& a,const CoastCase& input,int step,const std::string& ext,
           RecordReader& state) {
  const auto& model=*a.shared;
  const std::size_t unit=sizeof(float)*a.n;
  auto* last=a.arrays["last_mix"].allocate<int>(1);
  a.saved.emplace_back("last_mix");
  if (model.bluff()) {
    int version{},rank{},index{},active{};
    float time{},dt{};
    state.read({{&version,4},{&rank,4},{&index,4},{&time,4},{&dt,4}});
    check(version==20261021 && rank==a.rank && index==step && time==*a.f("gas_time") &&
          dt==input.shared.dt,"bluff flow clock");
    RecordReader side(input.restart/("bluff_shared."+ext));
    side.read({{&version,4},{&rank,4},{&index,4},{&dt,4},{&active,4},{last,4}});
    check(version==20261021 && index==step && rank==a.rank && dt==input.shared.dt &&
          active==int(input.shared.tcr),"bluff mixing clock");
    std::vector<float> tmp(12*a.n);
    auto* root=field(a,"mix_history",12);
    const int span=2*SharedMix::window;
    side.read({{tmp.data(),12*unit},{field(a,"rate_history",span),span*unit},
               {field(a,"rate_count"),unit}});
    side.finish();
    for (int d=0;d<12;++d)
      for (int p=0;p<a.n;++p) root[d*a.n+p]=tmp[12*p+d];
  } else {
    int version{},age{};
    state.read({{&version,4},{&age,4},{last,4}});
    check(version==(model.paired() ? 20261010 : 20260928) &&
          age==step-input.shared.first,"jet mixing clock");
    if (model.paired()) reference(a,input,state);
    auto* history=field(a,"mix_history",13);
    state.read(history,std::size_t(9)*a.n*sizeof(float));
    state.scalar(history+9*a.n,4*a.n);
    // A degenerate two-stream reference explicitly emits missing eta.
    // No previous derivative can use it: age is zero and the invalid
    // state is excluded as both local and upwind history. Keep the
    // state flag, and leave the archived physical fields untouched.
    for (int k=0;k<9;++k) for (int p=0;p<a.n;++p) {
      auto& v=history[k*a.n+p];
      if (std::isfinite(v)) continue;
      check(k==1 && model.paired() && std::isnan(v) && history[4*a.n+p]==7.f &&
            history[5*a.n+p]==0.f && history[10*a.n+p]==0.f &&
            history[11*a.n+p]==0.f && history[12*a.n+p]==0.f,
            "nonfinite active root history");
      v=0.f;
    }
    state.skip((model.paired() ? 20 : 30)*3*sizeof(double)); // passive moving observers
  }
  check(*last==step-1,"mixing history out of phase");
}
}  // namespace

void start_shared_history(CoastBlock& a) {
  // An empty history admits no upwind root. The first update is interval
  // zero, just before the step counter changes from zero to one.
  *a.arrays["gas_time"].allocate<float>(1)=0.f;
  *a.arrays["last_mix"].allocate<int>(1)=-1;
  a.saved.emplace_back("gas_time");
  a.saved.emplace_back("last_mix");
  const bool bluff=a.shared->bluff();
  field(a,"mix_history",bluff ? 12 : 13);
  if (bluff) {
    field(a,"rate_history",2*SharedMix::window);
    field(a,"rate_count");
  }
  field(a,"fsc2",a.pdf.components);
  field(a,"prev_rdot",a.pdf.components);
  field(a,"heat_fg");
  field(a,"sumn");
}

void import_shared(CoastBlock& a,const CoastArchive& archive,const CaseConfig& c) {
  const auto& input=archive.input;
  const auto ext=std::to_string(1000+a.rank).substr(1);
  const auto& model=*a.shared;
  const bool body=model.bluff();
  const std::string file=body ? "bluff_native." : model.paired() ? "research_history." : "j12_history.";
  RecordReader read(input.restart/(file+ext));
  *a.arrays["gas_time"].allocate<float>(1)=c.time;
  a.saved.emplace_back("gas_time");
  roots(a,input,c.step,ext,read);
  const std::size_t unit=sizeof(float)*a.n, columns=unit*a.pdf.components;
  const std::size_t all=unit*a.pdf.state_width();
  // The main archive supplies the independent flow and physical fields.
  // Use the already allocated step-start scratch space to test alignment.
  std::copy_n(a.f("p"),a.n,a.f("pold"));
  std::copy_n(a.f("f"),(a.pdf.state_width()-1)*a.n,a.f("fold"));
  read.read({{a.f("f"),all},{a.f("p"),unit},{a.f("rho"),unit},
             {a.f("rhold"),body ? unit : 0},{a.f("rhobar"),body ? unit : 0},
             {a.f("fbar"),body ? all-unit : 0},{nullptr,body ? unit : 0},
             {a.f("drhodt"),unit},{a.f("dpdt"),unit},{a.f("gi"),unit},
             {a.f("gj"),unit},{a.f("gk"),unit},{a.f("fi"),unit},
             {a.f("fj"),unit},{a.f("fk"),unit}});
  const int width=a.pdf.components;
  read.read({{a.f("fsc"),columns},{field(a,"fsc2",width),columns},{a.f("temp"),unit},
             {a.f("field_temperature"),unit*a.pdf.groups},{a.f("field_density"),unit*a.pdf.groups},
             {field(a,"prev_rdot",width),columns},{a.f("cs"),body ? unit : 0},
             {a.f("visc"),body ? unit : 0},{a.f("gam_sgs"),body ? unit : 0}});
  if (body) {
    // Turbulence statistics are off. Restore the velocity history used
    // by momentum. The disabled sampling accumulators do not feed it.
    read.read({{nullptr,4},{a.f("fstat"),10*unit},{nullptr,(7+5*width+9)*unit}});
  }
  read.finish();
  field(a,"heat_fg");
  field(a,"sumn");
  auto* f=a.f("f");
  const auto* before=a.f("fold");
  const auto* press=a.f("p");
  const auto* pold=a.f("pold");
  const auto* rho=a.f("rho");
  auto* derivative=a.f("drhodp");
  for (int p=0;p<a.n;++p) derivative[p]=press[p]>0.f ? rho[p]/press[p] : 0.f;
  a.each([&](int p,int,int,int) {
    check(press[p]==pold[p] && press[p]>0.f && rho[p]>0.f,"pressure or density");
    for (int j=0;j<a.pdf.flow+a.pdf.scalars;++j) {
      const int k=p+j*a.n;
      if (j<a.pdf.flow || j>=a.pdf.first_physical())
        check(f[k]==before[k],"unaligned primary and companion fields");
      check(std::isfinite(f[k]),"nonfinite auxiliary or physical field");
    }
  });
}

void check_shared(CoastBlock& a,int step) {
  const auto& model=*a.shared;
  check(*a.i("last_mix")==step-1 && *a.i("istep")==step &&
        *a.f("dtim")==model.control.dt,"native history clock");
  auto required=[&](const char* name,int width=1) {
    a.arrays.at(name).get<float>(std::size_t(width)*a.n);
  };
  required("mix_history",model.bluff() ? 12 : 13);
  if (model.bluff()) {
    required("rate_history",2*SharedMix::window);
    required("rate_count");
  }
  required("fsc2",a.pdf.components);
  required("prev_rdot",a.pdf.components);
  required("heat_fg"); required("sumn");
}
}  // namespace hundun::detail
