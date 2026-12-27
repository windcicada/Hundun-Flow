// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_step_detail.hpp"
#include "device_setup_detail.hpp"

#include <algorithm>
#include <cstring>
#include <type_traits>
#include <variant>
#include <vector>

namespace hundun::detail::device {
namespace {

using Word=unsigned long long;
static_assert(sizeof(Word)==8 && alignof(Word)>=alignof(double));

bool supports_image(const CoastBlock& a,Layout l) {
  return a.rank>=0 && a.blocks_x>=1 && a.blocks_z>=1 && a.rank<1LL*a.blocks_x*a.blocks_z && !a.routes &&
         a.acoustic && (a.mean_outlet!=a.radiation_outlet) && !a.liquid &&
         !a.variable_gas && !a.shared && a.scheme_d!=a.archive_absolute &&
         a.pdf.fields==JlSpecies::fields && a.pdf.species==JlSpecies::count &&
         a.pdf.patch_width()==JlSpecies::patch && l.tcr==a.scheme_d && l.fields==a.pdf.fields &&
         l.species==a.pdf.species && l.flow==a.pdf.flow && l.slots==a.pdf.state_width();
}

struct Segment {
  void *host,*image;
  std::size_t bytes;
};

template<class T>
T* plane(CoastBlock& a,const char* name,std::size_t count) {
  const auto entry=a.arrays.find(name);
  if(entry==a.arrays.end())return nullptr;
  auto* data=std::get_if<std::vector<T>>(&entry->second.values);
  return data && data->size()==count ? data->data() : nullptr;
}

// Use fields() for all offsets. No arithmetic on the gauge, the double
// acoustic inventory, enthalpy tails, signed roots or random words.
// The clock owner updates istep, niter and dtim. Separate online moments
// publish on output. The original fstat and immutable tcr_map stay on the host.
bool transfer_image(CoastBlock& a,Layout l,Fields f,bool publish) {
  if(!f.f || (l.tcr && (!f.root || !f.branch)))return false;
  const std::size_t n=a.n;
  auto pair=[&](const char* name,auto* image,std::size_t count) {
    using T=std::remove_pointer_t<decltype(image)>;
    return Segment{plane<T>(a,name,count),image,count*sizeof(T)};
  };
  const Segment parts[]={
    pair("acoustic_mass",f.mass,n), pair("acoustic_h",f.tail,n*l.fields),
    pair("rdot",f.rate,n*(l.species+1)), l.tcr ? pair("tcr_history",f.root,3*n) : Segment{},
    a.mean_outlet ? pair("outlet_speed",f.outlet,1) : Segment{}, pair("f",f.f,n*l.slots),
    pair("gi",f.face,n), pair("gj",f.face+n,n), pair("gk",f.face+2*n,n),
    pair("rho",f.rho,n), pair("p",f.p,n), pair("temp",f.temp,n),
    pair("dpdt",f.dpdt,n), pair("drhodt",f.drhodt,n), pair("drhodp",f.drhodp,n),
    pair("q",f.q,n), pair("eps",f.eps,n),
    pair("field_density",f.density,n*(l.fields+1)),
    pair("field_temperature",f.temperature,n*(l.fields+1)),
    pair("field_hdot",f.hdot,n*(l.fields+1)),
    pair("fsc",f.mean,n*(l.species+1)), pair("xrand",f.noise,3*l.fields),
    l.tcr ? pair("tcr_branch",f.branch,n) : Segment{}, a.rank ? Segment{} : pair("random",f.random,8)
  };
  // Check the complete mapping before changing any host state.
  for(const auto& x:parts)if(x.bytes && (!x.host || !x.image))return false;
  for(const auto& x:parts) {
    if(!x.bytes)continue;
    if(publish)std::memcpy(x.host,x.image,x.bytes);
    else std::memcpy(x.image,x.host,x.bytes);
  }
  return true;
}

}  // namespace

bool pack_image(CoastBlock& a,Layout layout,std::vector<unsigned long long>& image) {
  if(!supports_image(a,layout))return false;
  const auto bytes=image_bytes(layout,a.n);
  if(!bytes)return false;
  image.assign(bytes/sizeof(Word),0);
  return transfer_image(a,layout,fields(layout,a.n,image.data()),false);
}

bool publish_image(CoastBlock& a,Resident& run,const GasStep& step,bool visit) {
  const Layout layout{a.pdf.state_width(),a.pdf.flow,a.pdf.species,a.pdf.fields,a.scheme_d};
  if(!supports_image(a,layout) || *a.i("istep")!=committed(run))return false;
  const auto bytes=image_bytes(layout,a.n);
  std::vector<Word> image(bytes/sizeof(Word));
  if(!bytes || !snapshot(run,image.data(),bytes))return false;
  const auto state=fields(layout,a.n,image.data());
  if(!visit && !a.archive_absolute)return transfer_image(a,layout,state,true);

  // Only a completed advance has matching online choices. Weak and fallback
  // cells have no signed history from which to reconstruct these values.
  const std::size_t n=a.n;
  auto* absolute=plane<float>(a,"absolute_p",n);
  auto* pick=plane<float>(a,"tcr_kappa",n);
  auto* eta=plane<float>(a,"tcr_eta",n);
  auto* status=plane<float>(a,"tcr_status",n);
  const auto* flag=plane<int>(a,"imbflag",n);
  if(!absolute || !ledger(run).commits || !step.absolute || step.reactors.full!=a.n)return false;
  if(layout.tcr && (!pick || !eta || !status || !flag || !step.reactors.choice))return false;
  std::vector<material::Choice> choice(layout.tcr ? n : 0);
  std::vector<float> pressure(n);
  if((layout.tcr && !inspect(run,choice.data(),step.reactors.choice,n*sizeof(choice[0]))) ||
     !inspect(run,pressure.data(),step.absolute,n*sizeof(float)) ||
     !transfer_image(a,layout,state,true))return false;
  std::copy_n(pressure.data(),n,absolute);
  if(!layout.tcr)return true;

  // Match the physical boundary defaults from prepare_tcr and mix_tcr.
  // Choice is populated only for interior owners, never read its halos.
  std::fill_n(pick,n,1.f);
  std::fill_n(eta,n,0.f);
  std::fill_n(status,n,0.f);
  a.each([&](int p,int,int,int) {
    if(flag[p]!=1)return;
    pick[p]=choice[p].pick;
    eta[p]=choice[p].eta;
    status[p]=float(choice[p].code);
  });
  return true;
}

}  // namespace hundun::detail::device

#endif
