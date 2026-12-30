// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "spray_coast_step_detail.hpp"

#include <cmath>
#include <stdexcept>

namespace hundun::detail::coast_drops {
namespace {
// The injection deck tabulates the inverse size distribution in microns.
// Keep the operations in single precision up to and including check_rate.
struct DiameterTable {
  std::vector<float> d, cdf;
  explicit DiameterTable(const CoastSprayPlan& plan) {
    const int n=plan.diameter_classes;
    if (n<2 || plan.ring.empty()) throw std::runtime_error("invalid diameter distribution");
    d.resize(n+2);
    cdf.resize(n+2);
    const float q=plan.shape;
    const float x=plan.smd_m*1.e6f/std::exp(std::lgamma(1.f+3.f/q)-std::lgamma(1.f+2.f/q));
    const float lo=x*std::pow(-std::log(.999f),1.f/q);
    const float hi=x*std::pow(-std::log(.001f),1.f/q);
    const float delta=(hi-lo)/(n-1);
    for (int i=1;i<=n+1;++i) {
      d[i]=lo+delta*(i-1);
      cdf[i]=1.f-std::exp(-std::pow(d[i]/x,q));
    }
    cdf.back()=1.f;
  }

  float sample(float u) const {
    const auto j=std::lower_bound(cdf.begin()+1,cdf.end(),u)-cdf.begin();
    const float span=cdf[j]-cdf[j-1];
    if (!(span>0.f)) throw std::runtime_error("invalid injection CDF interval");
    return std::max(d[1],d[j-1]+(u-cdf[j-1])*(d[j]-d[j-1])/span);
  }
};

float injected_mass(float diameter, const CoastSprayPlan& plan) {
  const float d=diameter*1.e-6f;
  return (3.14159265f/6.f)*(d*d*d)*float(liquid_density(plan.temperature_k))*plan.multiplicity;
}
}  // namespace

// The leader samples points with replacement. A new draw at a repeated
// point updates the diameter of every pending injection at that point.
// Recount in original draw order to preserve the stopping decision.
void select_injection(const CoastSprayPlan& plan,float dt,float carry,ParcelStream& random,
                      Injection& batch) {
  const DiameterTable table(plan);
  float total=carry;
  while (total/dt<plan.rate_kg_s) {
    if (batch.count>=plan.max_added) throw std::runtime_error("injection capacity");
    const int point=int(std::lround(random.uniform()*float(plan.ring.size()-1)));
    batch.points[batch.count++]=point;
    batch.diameter[point]=table.sample(random.uniform());
    total=carry;
    for (int i=0;i<batch.count;++i)
      total+=injected_mass(batch.diameter[batch.points[i]],plan);
  }
}

float inject(const CoastSprayPlan& plan,const Injection& batch,int rank,ParcelStream& random,
             CoastSprayState& next,std::vector<Drop>& drops,CoastSprayReport& report) {
  const float angle=plan.deflection_rad+.5f*plan.spread_rad;
  const float axial=plan.speed_m_s*std::cos(angle), radial=axial*std::tan(angle);
  const auto& n=plan.axis;
  const float length=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
  float delivered=0.f;
  for (int i=0;i<batch.count;++i) {
    const auto point=batch.points[i];
    const auto& pt=plan.ring[point];
    if (rank!=pt.rank) continue;
    Drop d;
    d.position=pt.position_m;
    d.cell=pt.cell;
    // Hollow-ring injection consumes a normal even for a fixed cone angle.
    (void)random.normal();
    for (int j=0;j<3;++j)
      d.data[j]=axial*n[j]/length+radial*(d.position[j]-plan.center_m[j])/plan.radius_m;
    d.data[3]=d.data[6]=batch.diameter[point];
    d.data[4]=float(plan.multiplicity);
    d.data[5]=d.data[7]=plan.temperature_k;
    d.data[11]=random.lifetime();
    drops.push_back(d);
    const double kg=mass(d);
    report.injected_kg+=kg;
    report.liquid.observe(CoastLiquidBudget::injected,kg,d.data.data());
    delivered+=injected_mass(d.data[3],plan);
    ++report.injected;
  }
  if (next.injected>INT32_MAX-batch.count || next.added>INT32_MAX-batch.count)
    throw std::runtime_error("injection counter overflow");
  next.injected+=batch.count;
  next.added+=batch.count;
  return delivered;
}
}  // namespace hundun::detail::coast_drops
#endif
