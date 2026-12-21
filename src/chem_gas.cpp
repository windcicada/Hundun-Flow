// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_gas_detail.hpp"
#include "app_identity_detail.hpp"
#include <algorithm>
#include <cmath>
#include <dlfcn.h>
#include <fstream>
#include <stdexcept>

namespace hundun::detail {
void GasKernel::load(const std::string& path,const std::string& sha,const std::string& key) {
  std::ifstream input(path,std::ios::binary|std::ios::ate);
  const auto size=input.tellg();
  if (size<=0 || size>512*1024*1024) throw std::runtime_error("cannot read shared gas kernel");
  std::vector<std::uint8_t> buf(static_cast<std::size_t>(size));
  RuntimeSha256Digest digest{};
  if (!input.seekg(0).read(reinterpret_cast<char*>(buf.data()),size) ||
      !runtime_sha256_bytes({buf.data(),buf.size()},digest) || sha!=digest.data())
    throw std::runtime_error("gas library checksum mismatch on a worker");
  auto* handle=dlopen(path.c_str(),RTLD_LOCAL|RTLD_NOW);
  if (!handle) throw std::runtime_error(dlerror());
  library.reset(handle,[](void* p){dlclose(p);});
  const auto tag=reinterpret_cast<const char*(*)()>(dlsym(handle,"hf_tag"));
  rate=reinterpret_cast<Rate>(dlsym(handle,"hf_gas"));
  if (!tag || !rate || key!=tag()) throw std::runtime_error("incompatible gas kernel");
  const auto n=names.size();
  if (!n || to_phase.size()!=n || weights.size()!=n)
    throw std::runtime_error("gas layout mismatch");
  from_phase.assign(n,n);
  for (std::size_t i=0;i<n;++i) {
    auto j=to_phase[i];
    if (j>=n || from_phase[j]!=n) throw std::runtime_error("invalid species permutation");
    from_phase[j]=i;
  }
  scratch.resize(4*n);
}

void GasKernel::evaluate(double t,double p,const std::vector<double>& y,
                         std::vector<double>& wdot,std::vector<double>& cp,
                         std::vector<double>& h) const {
  const auto n=names.size();
  if (!rate || y.size()!=n || scratch.size()!=4*n)
    throw std::runtime_error("invalid gas input or kernel");
  auto* x=scratch.data();
  for (std::size_t i=0;i<n;++i) x[to_phase[i]]=y[i];
  if (rate(t,p,x,x+n,x+2*n,x+3*n)!=0)
    throw std::runtime_error("gas rates or thermal data outside the validated domain");
  wdot.resize(n); cp.resize(n); h.resize(n);
  for (std::size_t j=0;j<n;++j) {
    const std::size_t i=from_phase[j];
    wdot[i]=x[n+j];
    cp[i]=x[2*n+j];
    h[i]=x[3*n+j];
  }
}
}  // namespace hundun::detail
