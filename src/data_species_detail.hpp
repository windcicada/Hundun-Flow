// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace hundun::detail {

// Map solver components to mechanism order. Build once, before the first
// partition exchange. The inverse is also used by generated gas libraries.
template<class Index>
std::vector<Index> inverse_species(const std::vector<Index>& order) {
  const auto n=order.size();
  if (n==0 || n>std::size_t(std::numeric_limits<Index>::max()))
    throw std::runtime_error("invalid mechanism size");
  std::vector<Index> inverse(n,Index(n));
  for (std::size_t i=0;i<n;++i) {
    const auto j=std::size_t(order[i]);
    if (j>=n || std::size_t(inverse[j])!=n)
      throw std::runtime_error("invalid or repeated species index");
    inverse[j]=Index(i);
  }
  return inverse;
}

struct PdfPlan {
  static constexpr int flow=6;  // u, v, w, dp, Z and mean h
  static constexpr int passes=2;
  int fields{}, species{}, components{}, groups{}, scalars{}, equations{};
  std::vector<std::string> names;
  std::vector<int> order, inverse;
  bool reordered{};

  int state_width() const { return flow+scalars+1; }
  int patch_width() const { return flow+scalars+3; }
  int first_physical() const { return flow+components; }
  int slot(int i) const { return i-i%components+order[i%components]; }
  const int* mapping() const { return reordered ? order.data() : nullptr; }

  void bind(const std::vector<std::string>& phase, int physical,
            const std::vector<std::string>& requested={}) {
    if (phase.empty() || physical<2 || physical%2 ||
        (phase.size()+1)>(std::size_t(std::numeric_limits<int>::max())-flow-3)/
                        passes/(std::size_t(physical)+1))
      throw std::runtime_error("invalid PDF dimensions");
    fields=physical;
    species=int(phase.size());
    components=species+1;
    groups=fields+1;
    scalars=components*groups;
    equations=scalars*passes;
    names=requested.empty() ? phase : requested;
    if (names.size()!=phase.size()) throw std::runtime_error("incomplete PDF species list");
    order.clear();
    for (const auto& name:names) {
      auto it=std::find(phase.begin(),phase.end(),name);
      if (name.empty() || it==phase.end()) throw std::runtime_error("unknown PDF species "+name);
      order.push_back(int(it-phase.begin()));
    }
    inverse=inverse_species(order);
    reordered=!std::is_sorted(order.begin(),order.end());
    order.push_back(species);  // enthalpy follows the transported species
    inverse.push_back(species);
  }
};

}  // namespace hundun::detail
