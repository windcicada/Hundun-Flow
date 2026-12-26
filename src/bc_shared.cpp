// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_archive_detail.hpp"
#include "bc_dictionary_detail.hpp"
#include "data_initial_detail.hpp"
#include "pdf_shared_detail.hpp"

#include <numeric>

namespace hundun::detail {
namespace {
using namespace boundary;

struct Ring {
  float inner{},outer{},low{},high{},priority{},speed{},slope{},origin{},power{};
  std::vector<float> state;
  float velocity(float r) const {
    if (power>0.f) return speed*std::pow(std::max(1.f-r/origin,0.f),power);
    return speed+slope*(r-origin);
  }

  // Only the archive's explicit radial laws are recognized. No
  // expressions in a boundary file are evaluated as code.
  void profile(const Words& u) {
    check(u.size()>=4 && number(u.back())==0 && number(u[u.size()-2])==0,"axial jet velocity");
    if (u.size()==4 && (u[0]=="fixedvalue" || u[0]=="expression")) {
      speed=number(u[1]);
      return;
    }
    check(u[0]=="expression","jet velocity expression");
    std::string expression;
    for (std::size_t j=1;j+2<u.size();++j) expression+=u[j];
    int end=0;
    if (std::sscanf(expression.c_str(),"%f+%f*r-%f%n",&speed,&slope,&origin,&end)==3 &&
        std::size_t(end)==expression.size() && std::isfinite(speed+slope+origin)) return;
    float ratio{};
    end=0;
    check(std::sscanf(expression.c_str(),"%f*%f*max1-r/%f,0^%f%n",&speed,&ratio,&origin,&power,&end)==4 &&
          std::size_t(end)==expression.size() && origin>0 && power>0 && std::isfinite(ratio*speed),
          "unsupported radial law "+expression);
    speed*=ratio;
  }

  void material(CoastBlock& a,std::vector<double> y,double t,double p,bool mole) {
    const auto& w=a.shared->phase.identity().molecular_weights_kg_per_kmol;
    const int ns=a.pdf.species,width=a.pdf.patch_width();
    double mass=0.;
    for (int k=0;k<ns;++k) {
      check(y[k]>=0.,"negative inlet composition");
      if (mole) y[k]*=w[k];
      mass+=y[k];
    }
    check(mass>0.,"empty inlet composition");
    for (auto& v:y) v/=mass;
    GasPoint point;
    check(a.shared->phase.pt(p,t,y.data(),point),"inlet state");
    state.assign(width,0.f);
    for (int field=0;field<a.pdf.groups;++field) {
      auto* dst=state.data()+a.pdf.flow+field*a.pdf.components;
      for (int k=0;k<ns;++k) dst[k]=float(y[k]/w[k]);
      dst[ns]=float(point.h);
    }
    state[width-3]=float(t);
    state[width-2]=float(p);
    state[width-1]=float(point.rho);
  }
};

struct Side {
  float first{},last{},priority{};
  int face{},label{};
};

struct Profile {
  std::vector<Ring> rings;
  std::vector<Side> sides;
  bool exit{};

  const Ring& at(float x,float r) const {
    const Ring* selected=nullptr;
    for (const auto& entry:rings)
      if (r>=entry.inner && r<=entry.outer && x>=entry.low && x<=entry.high &&
          (!selected || entry.priority>=selected->priority)) selected=&entry;
    check(selected!=nullptr,"unmatched inlet at x="+std::to_string(x)+", r="+std::to_string(r));
    return *selected;
  }

  void premixed(CoastBlock& a) {
    // The bluff restart has no boundary dictionary. Its fixed profile
    // is the propane/air inflow of the native steady configuration.
    Ring ring;
    ring.outer=ring.high=1.e20f; ring.low=-ring.high;
    ring.speed=18.3f;
    auto& phase=a.shared->phase;
    std::vector<double> x(a.pdf.species);
    x[phase.index("C3H8")]=.85f;
    x[phase.index("O2")]=5.;
    x[phase.index("N2")]=5./.264f;
    ring.material(a,x,298.15,a.shared->pressure,true);
    rings.push_back(std::move(ring));
    exit=true;
  }

  void read(CoastBlock& a,const CoastCase& input) {
    auto& mix=*a.shared;
    mix.pressure=input.pressure;
    mix.length=input.length;
    mix.sigma=input.sigma;
    if (mix.bluff()) {premixed(a);return;}
    auto in=tokens(input.boundary);
    std::string key,tag,brace;
    check((in>>key>>tag>>brace) && key=="version" && tag=="1" && brace==";","dictionary version");
    while (in>>key) {
      check(key=="patch" && (in>>tag>>brace) && brace=="{","expected a boundary patch");
      Dictionary dict;
      dict.read(in);
      if (dict.word("enabled")=="false") continue;
      const auto kind=dict.word("kind"),type=dict.word("type"),side=dict.word("selector.side");
      const auto source=dict.word("selector.source");
      check(source=="physicalboundary" || source=="externalboundary","jet boundary source");
      dict.take(dict.has("selector.markers") ? "selector.markers" : "selector.marker");
      const float priority=number(dict.word("priority"));
      dict.word("allowempty");
      const auto mark=dict.word("targetmarker");
      if (kind=="inlet" && type=="fixedvelocityinlet" && mark=="-1" && side=="south") {
        dict.expect("writepressureghost","false");
        dict.expect("selector.region","cylinderring");
        dict.expect("selector.axis","x");
        dict.expect("selector.axialcoordinate","x");
        check(dict.pair("selector.center")==Values{0.f,0.f},"noncentral jet");
        const auto radial=dict.pair("selector.radiusrange"),axial=dict.pair("selector.axialrange");
        Ring ring;
        ring.priority=priority;
        ring.inner=radial[0];ring.outer=radial[1];
        ring.low=axial[0];ring.high=axial[1];
        ring.profile(dict.take("u"));
        const float t=dict.fixed("t"),p=dict.fixed("p");
        const auto format=dict.word("composition");
        check(format=="volumefraction" || format=="massfraction","inlet basis");
        dict.expect("composition.normalize","true");
        std::vector<double> y(a.pdf.species);
        for (int k=0;k<a.pdf.species;++k) {
          auto name=a.pdf.names[k];
          for (auto& ch:name) if (ch>='A' && ch<='Z') ch=char(ch-'A'+'a');
          const auto component="composition."+name;
          if (dict.has(component)) y[k]=number(dict.word(component));
        }
        ring.material(a,y,t,p,format=="volumefraction");
        rings.push_back(std::move(ring));
      } else if (kind=="outlet" && side=="north" && mark=="-60") {
        if (dict.has("selector.region")) dict.expect("selector.region","all");
        check(!exit && (type=="relaxedpressureoutlet" || type=="legacynscbcoutlet"),
              "characteristic pressure outlet");
        mix.pressure=dict.fixed("p");
        dict.fixed("t");
        mix.sigma=number(dict.word("relaxationsigma"));
        mix.length=number(dict.word("characteristiclength"));
        dict.expect("pressurerampsteps","0");
        mix.reverse_flow=type=="relaxedpressureoutlet";
        if (mix.reverse_flow)
          check(number(dict.word("backflow.normalfraction"))==1 &&
                number(dict.word("backflow.tangentialdamping"))==1 &&
                number(dict.word("backflow.scalarblend"))==0,"relaxed backflow law");
        check(mix.sigma>=0 && mix.pressure>0 && mix.length>0,"outlet scales");
        exit=true;
      } else if (type=="legacyside" && side=="all" && (mark=="-3" || mark=="-6")) {
        dict.expect("selector.region","box");
        const auto x=dict.take("selector.bounds");
        check(x.size()==6 && number(x[2])<=-1.e10f && number(x[3])>=1.e10f &&
              number(x[4])<=-1.e10f && number(x[5])>=1.e10f,"side map bounds");
        sides.push_back({number(x[0]),number(x[1]),priority,-1,mark=="-6" ? -6 : -3});
      } else if (type=="slipwall" && side=="left" && mark=="-3") {
        sides.push_back({-1.e20f,1.e20f,priority,4,-3});
      } else check(false,"unsupported shared boundary "+tag);
      dict.finish();
    }
    check(exit && !rings.empty(),"missing jet inlet or outlet");
  }
};
}  // namespace

void shared_boundary(CoastBlock& a,CoastArchive& out) {
  const auto& input=out.input;
  Profile profile;
  profile.read(a,input);
  const auto cs=a.arrays["cs"].allocate<float>(a.n);
  std::fill_n(cs,a.n,2.5f*input.cs0*input.cs0);
  const int width=a.pdf.patch_width();
  const char* patch[]={"fsth","fnth","fwst","fest","flft","frht"};
  const char* mask[]={"ibs","ibn","ibw","ibe","ibl","ibr"};
  const int dims[]={a.nx+4,a.ny+4,a.nz+4};
  float* values[6];
  int* markers[6];
  for (int face=0;face<6;++face) {
    auto& plane=a.arrays[patch[face]];
    const int count=a.n/dims[face/2];
    values[face]=plane.allocate<float>(std::size_t(width)*count);
    markers[face]=a.i(mask[face]);
    plane.shape={4,2,1,width,1,count};
  }
  const auto* x=a.f("x"),*y=a.f("y"),*z=a.f("z");
  const auto bc=predictor_boundary(a);
  bc.faces([&](int face,int index,int,int q,int mark) {
    if (mark==-100) return;
    if (face==0 && mark==-1) {
      const float r=std::sqrt(y[q]*y[q]+z[q]*z[q]);
      const auto& inlet=profile.at(x[q],r);
      auto* dst=values[face]+width*index;
      std::copy(inlet.state.begin(),inlet.state.end(),dst);
      dst[0]=inlet.velocity(r);
      check(std::isfinite(dst[0]),"invalid jet inlet velocity");
    } else if (face==1 && mark==-2) {
      markers[face][index]=-60;
    } else if (mark==-5) {
      const Side* side=nullptr;
      for (const auto& s:profile.sides)
        if ((s.face<0 || s.face==face) && x[q]>=s.first && x[q]<=s.last &&
            (!side || s.priority>=side->priority)) side=&s;
      if (side) markers[face][index]=side->label;
    } else check(false,"unexpected LES face");
  });
}

// The composition at each radius is prescribed by the same patches as
// the inlet. For a paired jet, form the reference in mass units and
// derive complete oxidation from the actual atoms of the named fuel.
void start_shared_fields(CoastBlock& a,const CoastCase& input) {
  Profile profile;
  profile.read(a,input);
  const auto& init=input.initial;
  const auto& mix=*a.shared;
  const auto& gas=mix.phase;
  const auto& id=gas.identity();
  const auto& w=id.molecular_weights_kg_per_kmol;
  const int ns=a.pdf.species,offset=a.pdf.flow,t=a.pdf.patch_width()-3;
  if (mix.paired()) {
    auto* ref=a.arrays["two_stream"].allocate<double>(6*ns+5);
    a.saved.emplace_back("two_stream");
    const auto* lean=profile.at(0.f,float(init.lean)).state.data()+offset;
    const auto* rich=profile.at(0.f,float(init.rich)).state.data()+offset;
    const int fuel=gas.index(init.fuel),o2=gas.index("O2");
    ref[gas.index(init.progress)]=init.sign;
    ref[6*ns+2]=fuel;
    ref[6*ns+3]=o2;
    ref[6*ns+4]=init.consumed;
    auto* nu=ref+3*ns+2;
    for (int k=0;k<ns;++k) {
      double beta=0.;
      for (std::size_t j=0;j<id.element_names.size();++j) {
        const auto& name=id.element_names[j];
        const double n=id.element_counts[k*id.element_names.size()+j];
        beta+=n*(name=="C" ? 2. : name=="H" ? .5 : name=="O" ? -1. : 0.);
        if (k!=fuel || !n) continue;
        if (name=="C") nu[gas.index("CO2")]=n;
        else if (name=="H") nu[gas.index("H2O")]=.5*n;
        else check(name=="O","only C/H/O fuels support this progress reference");
      }
      ref[ns+k]=beta;
      ref[2*ns+k]=w[k];
      ref[3*ns]+=beta*lean[k];
      ref[3*ns+1]+=beta*rich[k];
      ref[4*ns+2+k]=w[k]*lean[k];
      ref[5*ns+2+k]=w[k]*rich[k];
    }
    nu[fuel]=-1.;
    nu[o2]=-.5*ref[ns+fuel];
    check(nu[o2]<0. && rich[fuel]>lean[fuel] && lean[o2]>0.,
          "invalid oxidizer or fuel in two-stream definition");
  }

  GasInitial state{a};
  const auto *x=a.f("x"),*y=a.f("y"),*z=a.f("z");
  std::vector<float> q(ns+1);
  std::vector<double> mass(ns);
  a.each([&](int p,int,int,int) {
    const float r=std::sqrt(y[p]*y[p]+z[p]*z[p]);
    const auto& ring=profile.at(0.f,r);
    const auto* in=ring.state.data();
    const float pressure=in[t+1];
    float temp=in[t],rho=in[t+2];
    std::copy_n(in+offset,ns+1,q.data());
    if (mix.bluff()) {
      // The spanwise homogeneous hot kernel is part of the initial
      // enthalpy, not an additional source during time advancement.
      const double dx=(x[p]-init.center)/init.width,dy=y[p]/init.width;
      temp+=float((init.temperature-temp)*std::exp(-dx*dx-dy*dy));
      for (int k=0;k<ns;++k) mass[k]=w[k]*q[k];
      GasPoint point;
      check(gas.pt(pressure,temp,mass.data(),point),"wake thermal state");
      q[ns]=float(point.h);
      rho=float(point.rho);
    }
    state.impose(p,q.data(),pressure,temp,rho);
    state.derivative[p]=rho/pressure;
    state.f[p]=ring.velocity(r);
    check(std::isfinite(state.f[p]),"inlet extension");
  });
}
}  // namespace hundun::detail
