// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_samples_detail.hpp"
#include "io_coast_case_detail.hpp"
#include "io_coast_detail.hpp"
#include "io_records_detail.hpp"
#include "chem_coast_detail.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace hundun::detail {

// Historic COAST statistics are right-endpoint time averages. They have
// no Favre moments and no second moments of pressure or heat release.
void CoastSamples::read_prior(CoastBlock& a,const CoastCase& in,int last) {
  if (in.statistics_start_step>last || a.has("inlet_blend"))
    throw std::runtime_error("incompatible statistics start or fuel");
  const std::size_t n=a.n;
  const int ns=a.pdf.species;
  const auto suffix=a.suffix();
  RecordReader source(in.restart/("restart.stat"+suffix.substr(0,suffix.size()-4)));
  float elapsed{};
  source.scalar(&elapsed,1);
  if (!(elapsed>0)) throw std::runtime_error("invalid COAST statistics duration");
  auto* f=a.f("fstat");
  source.read(f,10*n*sizeof(float));
  source.skip(7*n*sizeof(float)); // subgrid stresses
  // The two original pressure-based decks save 49 scalar planes.
  // Read up to the actual species/thermal channels, ignore phase data.
  std::vector<float> chem(49*n),p(n);
  if (2*ns+8>49) throw std::runtime_error("unsupported chemistry statistics shape");
  source.read(chem.data(),chem.size()*sizeof(float));
  source.skip(216*n*sizeof(float));
  std::array<char,33> format{};
  source.read(format.data(),format.size());
  if (std::string(format.data(),format.size())!="COAST_PRESSURE_MEAN_V1           ")
    throw std::runtime_error("missing COAST pressure statistics");
  source.read(p.data(),n*sizeof(float));
  source.finish();
  const int fuel_index=a.liquid ? a.pdf.inverse.at(6) : int(JlSpecies::ch4);
  auto* origin=a.d("sample_origin");
  auto* species=a.d("sample_species");
  auto* rows=a.d("sample_cells");
  auto* initial=a.d("sample_initial");
  auto* magnitude=in.spray() ? a.d("sample_magnitude") : nullptr;
  const float* fluid=a.f("imbflag_real");
  origin[0]=elapsed;
  origin[1]=last;
  auto restore=[&](double x,double xx,double& avg,double& sum,int channel) {
    if (!std::isfinite(x) || !std::isfinite(xx))
      throw std::runtime_error("nonfinite statistics input");
    avg=x;
    const double m2=xx-x*x;
    if (m2<0) {
      ++origin[2+channel];
      origin[5+channel]=std::max(origin[5+channel],-m2);
    }
    sum=std::max(0.,m2)*elapsed;
  };
  a.each([&](int j,int x,int y,int z) {
    if (fluid[j]!=1.f) return;
    const auto q=x+a.nx*(y+a.ny*z);
    auto* row=rows+std::size_t(q)*stride;
    for (int d=0;d<3;++d)
      restore(f[j+d*n],f[j+(d+3)*n],row[mean+d],row[moment+d],0);
    restore(chem[j+(2*ns+1)*n],chem[j+(2*ns+2)*n],
            row[mean+temperature],row[moment+temperature],1);
    auto* mix=species+std::size_t(q)*2*ns;
    for (int d=0;d<ns;++d)
      restore(chem[j+d*n],chem[j+(ns+d)*n],mix[d],mix[ns+d],2);
    row[mean+fuel]=mix[fuel_index];
    row[moment+fuel]=mix[ns+fuel_index];
    initial[3*q]=p[j];
    if (!a.acoustic) row[mean+pressure]=p[j];
    const double heat=chem[j+(2*ns+4)*n];
    // Spray archives contain |mean(q_dot)| averaged over time. Gas
    // archives contain signed heat release. Never combine their clocks.
    if (magnitude) magnitude[q]=heat;
    else row[mean+power]=heat;
    if (!std::isfinite(p[j]) || !std::isfinite(heat) || (magnitude && heat<0.))
      throw std::runtime_error("nonfinite pressure or heat statistics");
  });
}

} // namespace hundun::detail
#endif
