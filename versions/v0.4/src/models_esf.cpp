// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09 Philox address fold and balanced Wiener
// explicitly ported from HUNDUN governance 8ffdf2b; no field storage, driver,
// schema or RNG cursor retained.
#include "models_esf_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace hundun::v04::esf::detail {
namespace {
std::size_t checked_capacity(std::size_t species, std::size_t fields, bool deterministic) {
  if (species == 0 || !(deterministic ? fields==1 : valid_field_count(fields)) ||
      species > std::numeric_limits<std::size_t>::max() / fields / sizeof(double) - 1)
    throw std::invalid_argument("invalid ESF prepared species capacity");
  return species;
}
std::uint32_t rot(std::uint32_t x, unsigned n) noexcept {
  return (x << n) | (x >> (32 - n));
}
bool fraction_tuple(const double *y, std::size_t n) noexcept {
  double sum = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(y[i]) || y[i] < 0 || y[i] > 1)
      return false;
    sum += y[i];
  }
  return std::abs(sum - 1) <= 2e-12;
}
bool auxiliary_tuple(const double* y,std::size_t n) noexcept {
  long double sum=0;
  for (std::size_t i=0;i<n;++i) {
    if (!std::isfinite(y[i])) return false;
    sum+=y[i];
  }
  return std::abs(sum-1)<=2e-12 && std::isfinite(y[n]);
}
} // namespace
AuxiliaryCoordinatesReport auxiliary_eos_coordinates(const View& raw,
    portable::Revision expected,double* y,std::size_t capacity) noexcept {
  AuxiliaryCoordinatesReport report;
  if ((raw.owner && !raw.owner->valid(raw)) || raw.revision!=expected ||
      raw.revision.algorithm_version!=1) {
    report.status=portable::Status::stale_revision;return report;
  }
  const auto ns=raw.species;
  if (!ns || ns>std::numeric_limits<std::size_t>::max()/sizeof(double)-1 ||
      raw.fields!=1 || !raw.values || !y) return report;
  if (capacity<ns) {report.status=portable::Status::capacity_exceeded;return report;}
  const auto input=reinterpret_cast<std::uintptr_t>(raw.values);
  const auto output=reinterpret_cast<std::uintptr_t>(y);
  const auto bytes=ns*sizeof(double);
  if (input>UINTPTR_MAX-bytes-sizeof(double) || output>UINTPTR_MAX-bytes ||
      (input<output+bytes && output<input+bytes+sizeof(double)) ||
      !auxiliary_tuple(raw.values,ns)) return report;
  long double positive=0,added=0;
  for (std::size_t s=0;s<ns;++s) {
    if (raw.values[s]>0) positive+=raw.values[s];
    else added-=raw.values[s];
  }
  const double weight=static_cast<double>(positive);
  const double change=static_cast<double>(added);
  const double h=static_cast<double>(raw.values[ns]/positive);
  if (!std::isfinite(weight) || weight<=0 || !std::isfinite(change) || !std::isfinite(h))
    return report;
  for (std::size_t s=0;s<ns;++s)
    y[s]=static_cast<double>(std::max(0.,raw.values[s])/positive);
  report.positive_weight_sum=weight;
  report.added_positive_weight=change;
  report.query_enthalpy_j_per_kg=h;
  report.revision=raw.revision;
  report.status=portable::Status::success;
  return report;
}
portable::Status auxiliary_pressure_state(const AuxiliaryCoordinatesReport& coordinates,
    const portable::GasSample& sample,portable::Revision expected,
    std::uint64_t composition,AuxiliaryPressureState& out) noexcept {
  if(coordinates.status!=portable::Status::success)
    return portable::Status::invalid_input;
  if(sample.revision!=expected || coordinates.revision!=expected || expected.algorithm_version!=1)
    return portable::Status::stale_revision;
  if(sample.composition_fingerprint!=composition)
    return portable::Status::identity_mismatch;
  const double weight=coordinates.positive_weight_sum;
  if(coordinates.status!=portable::Status::success || !std::isfinite(weight) || weight<=0 ||
     !std::isfinite(coordinates.query_enthalpy_j_per_kg) ||
     !std::isfinite(sample.enthalpy_j_per_kg) ||
     std::abs(sample.enthalpy_j_per_kg-coordinates.query_enthalpy_j_per_kg)>
         1e-10*std::max(1.,std::abs(coordinates.query_enthalpy_j_per_kg)) ||
     !std::isfinite(sample.density_kg_per_m3) || sample.density_kg_per_m3<=0 ||
     !std::isfinite(sample.pressure_pa) || sample.pressure_pa<=0 ||
     !std::isfinite(sample.temperature_k) || sample.temperature_k<=0 ||
     !std::isfinite(sample.cp_j_per_kg_k) || sample.cp_j_per_kg_k<=0)
    return portable::Status::invalid_input;
  AuxiliaryPressureState candidate;
  candidate.revision=expected;candidate.composition_fingerprint=composition;
  candidate.density_kg_per_m3=sample.density_kg_per_m3/weight;
  candidate.density_pressure_derivative=candidate.density_kg_per_m3/sample.pressure_pa;
  // rho0=rhoq/M and hq=h0/M: both density scaling and the enthalpy
  // coordinate contribute a factor 1/M to this derivative.
  candidate.density_enthalpy_derivative=-candidate.density_kg_per_m3/weight/
      sample.cp_j_per_kg_k/sample.temperature_k;
  if(!std::isfinite(candidate.density_kg_per_m3) || candidate.density_kg_per_m3<=0 ||
     !std::isfinite(candidate.density_pressure_derivative) || candidate.density_pressure_derivative<=0 ||
     !std::isfinite(candidate.density_enthalpy_derivative) || candidate.density_enthalpy_derivative>=0)
    return portable::Status::invalid_input;
  out=candidate;
  return portable::Status::success;
}
DualStateReport dual_state_moments(const DualStateRequest& q,
                                  DualStateOutput out) noexcept {
  DualStateReport report;
  const auto& a=q.stochastic;
  const auto& b=q.auxiliary;
  if ((a.owner && !a.owner->valid(a)) || (b.owner && !b.owner->valid(b)) ||
      a.revision!=q.expected_revision || b.revision!=q.expected_revision ||
      a.revision.algorithm_version!=1) {
    report.status=portable::Status::stale_revision;return report;
  }
  if (a.composition_fingerprint!=b.composition_fingerprint) {
    report.status=portable::Status::identity_mismatch;return report;
  }
  const auto ns=a.species,n=a.fields;
  if (!ns || ns>std::numeric_limits<std::size_t>::max()/(maximum_fields*sizeof(double))-1 ||
      !(n==1 || valid_field_count(n)) || b.fields!=1 || b.species!=ns ||
      !a.values || !b.values || !q.stochastic_densities_kg_per_m3 ||
      !out.physical_mean || !out.physical_variance ||
      !std::isfinite(q.auxiliary_density_kg_per_m3) ||
      q.auxiliary_density_kg_per_m3<=0) return report;
  const auto stride=ns+1,bytes=stride*sizeof(double);
  if (out.capacity<stride) {
    report.status=portable::Status::capacity_exceeded;return report;
  }
  const auto overlaps=[](const double* p,std::size_t pb,
                         const double* r,std::size_t rb) noexcept {
    const auto x=reinterpret_cast<std::uintptr_t>(p);
    const auto y=reinterpret_cast<std::uintptr_t>(r);
    return x>UINTPTR_MAX-pb || y>UINTPTR_MAX-rb || (x<y+rb && y<x+pb);
  };
  if (overlaps(out.physical_mean,bytes,out.physical_variance,bytes)) return report;
  for (const auto* output:{out.physical_mean,out.physical_variance})
    if (overlaps(output,bytes,a.values,n*bytes) ||
        overlaps(output,bytes,b.values,bytes) ||
        overlaps(output,bytes,q.stochastic_densities_kg_per_m3,n*sizeof(double)))
      return report;
  if (!auxiliary_tuple(b.values,ns)) return report;
  long double specific_volume=0;
  for (std::size_t f=0;f<n;++f) {
    const double rho=q.stochastic_densities_kg_per_m3[f];
    if (!fraction_tuple(a.values+f*stride,ns) ||
        !std::isfinite(a.values[f*stride+ns]) || !std::isfinite(rho) || rho<=0)
      return report;
    specific_volume+=(1.L/rho)/n;
  }
  const double density=static_cast<double>(1.L/specific_volume);
  if (!std::isfinite(density) || density<=0) return report;
  const auto moments=[&](std::size_t c,double& mean,double& variance) noexcept {
    long double average=0,spread=0;
    for (std::size_t f=0;f<n;++f) average+=static_cast<long double>(a.values[f*stride+c])/n;
    for (std::size_t f=0;f<n;++f) {
      const long double delta=static_cast<long double>(a.values[f*stride+c])-average;
      spread+=delta*delta/n;
    }
    mean=static_cast<double>(average);variance=static_cast<double>(spread);
    return std::isfinite(mean) && std::isfinite(variance);
  };
  // Stage the product-sized tuples so a failed preflight (including
  // overflow in the enthalpy variance) leaves both outputs untouched.
  // Larger standalone requests keep the allocation-free second pass.
  std::array<double,UINT8_MAX> means,variances;
  const bool stage=stride<=means.size();
  double gap=0;
  for (std::size_t c=0;c<stride;++c) {
    double mean,variance;
    if (!moments(c,mean,variance)) return report;
    if (stage) { means[c]=mean; variances[c]=variance; }
    const double difference=mean-b.values[c];
    if (!std::isfinite(difference)) return report;
    if (c<ns) gap=std::max(gap,std::abs(difference));
    else report.enthalpy_mean_gap_j_per_kg=difference;
  }
  if (stage) {
    std::copy_n(means.data(),stride,out.physical_mean);
    std::copy_n(variances.data(),stride,out.physical_variance);
  } else {
    for (std::size_t c=0;c<stride;++c)
      moments(c,out.physical_mean[c],out.physical_variance[c]);
  }
  report.revision=a.revision;
  report.composition_fingerprint=a.composition_fingerprint;
  report.statistical_density_kg_per_m3=density;
  report.pressure_density_kg_per_m3=q.auxiliary_density_kg_per_m3;
  report.max_species_mean_gap=gap;
  report.status=portable::Status::success;
  return report;
}
std::array<std::uint32_t, 4>
philox_words(std::array<std::uint32_t, 4> c,
             std::array<std::uint32_t, 2> k) noexcept {
  for (unsigned r = 0; r < 10; ++r) {
    const std::uint64_t a = std::uint64_t(0xd2511f53U) * c[0],
                        b = std::uint64_t(0xcd9e8d57U) * c[2];
    c = {std::uint32_t(b >> 32) ^ c[1] ^ k[0], std::uint32_t(b),
         std::uint32_t(a >> 32) ^ c[3] ^ k[1], std::uint32_t(a)};
    k[0] += 0x9e3779b9U;
    k[1] += 0xbb67ae85U;
  }
  return c;
}
std::array<std::uint32_t, 4> philox(const CounterAddress &a,
                                    std::uint32_t lane) noexcept {
  return philox_words({std::uint32_t(a.accepted_step),
                       std::uint32_t(a.accepted_step >> 32),
                       a.field_pair ^ rot(a.spatial_direction, 11),
                       lane ^ rot(a.stochastic_stage, 17)},
                      {std::uint32_t(a.seed) ^ rot(a.purpose, 5),
                       std::uint32_t(a.seed >> 32) ^ rot(1, 23)});
}
portable::Status balanced_wiener(std::size_t n, double dt,
    const CounterAddress &a, std::array<double, 3>* increments,
    std::size_t capacity) noexcept {
  if (!valid_field_count(n) || !increments || !std::isfinite(dt) || dt < 0)
    return portable::Status::invalid_input;
  if (capacity < n) return portable::Status::capacity_exceeded;
  for (std::size_t p = 0; p < n / 2; ++p)
    for (unsigned d = 0; d < 3; ++d) {
      auto x = a;
      x.field_pair = std::uint32_t(p);
      x.spatial_direction = d;
      const double w = dt == 0
                           ? 0
                           : ((philox(x, 0x57494e31U)[0] & 1) ? -std::sqrt(dt)
                                                              : std::sqrt(dt));
      increments[2 * p][d] = w;
      increments[2 * p + 1][d] = -w;
    }
  return portable::Status::success;
}
portable::Status iem_factor(double dt, double tau, double control,
                            double &f) noexcept {
  if (!std::isfinite(dt) || dt < 0 || !std::isfinite(tau) || tau <= 0 ||
      !std::isfinite(control) || control < 0)
    return portable::Status::invalid_input;
  f = (dt == 0 || control == 0)
          ? 1
          : std::exp(-0.5 * std::cbrt(control) * (dt / tau));
  return std::isfinite(f) ? portable::Status::success
                          : portable::Status::invalid_input;
}
portable::Status iem_source(double volume, double molecular, double turbulent,
    double cd, double control, double mean, IemSource& out) noexcept {
  if (!std::isfinite(volume) || volume <= 0 || !std::isfinite(molecular) ||
      molecular < 0 || !std::isfinite(turbulent) || turbulent < 0 ||
      !std::isfinite(cd) || cd < 0 || !std::isfinite(control) || control < 0 ||
      !std::isfinite(mean))
    return portable::Status::invalid_input;
  const double beta = cd == 0 || control == 0 ? 0 :
      .5 * cd * std::cbrt(control) * (molecular + turbulent) /
          std::pow(volume, 2. / 3.);
  const double source = beta * mean;
  if (!std::isfinite(beta) || !std::isfinite(source))
    return portable::Status::invalid_input;
  out = {source, beta};
  return portable::Status::success;
}
portable::Status correct_species_flux(const double *y, const double *raw,
                                      std::size_t n, double *out) noexcept {
  if (!y || !raw || !out || n == 0 || !fraction_tuple(y, n))
    return portable::Status::invalid_input;
  double sum = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(raw[i]))
      return portable::Status::invalid_input;
    sum += raw[i];
  }
  if (!std::isfinite(sum))
    return portable::Status::invalid_input;
  // Preflight before touching caller output, including overflow.
  for (std::size_t i = 0; i < n; ++i)
    if (!std::isfinite(raw[i] - y[i] * sum))
      return portable::Status::invalid_input;
  for (std::size_t i = 0; i < n; ++i)
    out[i] = raw[i] - y[i] * sum;
  return portable::Status::success;
}
StochasticSourceReport stochastic_source(const StochasticSourceRequest& q,
    double* out) noexcept {
  StochasticSourceReport report;
  if (!q.values || !q.gradients || !q.lower || !q.upper || !out || !q.components ||
      q.components>std::numeric_limits<std::size_t>::max()/(3*sizeof(double)) ||
      !std::isfinite(q.density) || q.density<=0 ||
      !std::isfinite(q.molecular_viscosity) || q.molecular_viscosity<0 ||
      !std::isfinite(q.turbulent_viscosity) || q.turbulent_viscosity<0 ||
      !std::isfinite(q.molecular_schmidt) || q.molecular_schmidt<=0 ||
      !std::isfinite(q.turbulent_schmidt) || q.turbulent_schmidt<=0 ||
      !std::isfinite(q.dt) || q.dt<=0) return report;
  const auto output_begin=reinterpret_cast<std::uintptr_t>(out);
  const auto bytes=q.components*sizeof(double);
  if(output_begin>UINTPTR_MAX-bytes) return report;
  const auto overlaps=[&](const double* input,std::size_t input_bytes) noexcept {
    const auto begin=reinterpret_cast<std::uintptr_t>(input);
    return begin>UINTPTR_MAX-input_bytes ||
        (begin<output_begin+bytes && output_begin<begin+input_bytes);
  };
  if(overlaps(q.values,bytes) || overlaps(q.gradients,3*bytes) ||
     overlaps(q.lower,bytes) || overlaps(q.upper,bytes)) return report;
  for (double value:q.wiener) if (!std::isfinite(value)) return report;
  const double gamma=q.turbulent_viscosity/q.turbulent_schmidt+
      q.molecular_viscosity/q.molecular_schmidt;
  const double amplitude=std::sqrt(2*gamma/q.density);
  const double density_rate=q.density/q.dt;
  if (!std::isfinite(amplitude) || !std::isfinite(density_rate)) return report;
  const auto increment=[&](std::size_t c) noexcept {
    double value=0;
    for (unsigned d=0;d<3;++d)
      value+=amplitude*q.wiener[d]*q.gradients[3*c+d];
    return value;
  };
  const auto resolution=[&](std::size_t c) noexcept {
    return 32*std::numeric_limits<double>::epsilon()*
        std::max({1.,std::abs(q.lower[c]),std::abs(q.upper[c])});
  };
  const auto within_bounds=[&](std::size_t c) noexcept {
    return q.values[c]>=q.lower[c] && q.values[c]<=q.upper[c];
  };
  const auto canonical_increment=[&](std::size_t c,double delta) noexcept {
    // Trace-species gradient roundoff can otherwise switch the whole Y/h
    // source between full strength and zero. Keep the original state bounds.
    return q.canonicalize_roundoff && within_bounds(c) &&
        std::abs(delta)<=resolution(c) ? 0. : delta;
  };
  const auto available_distance=[&](std::size_t c,double distance) noexcept {
    // A remaining distance at roundoff scale carries little reliable relative
    // precision. It cannot set a resolvable change in every other component.
    // Zero capacity gives a conservative common factor and preserves Y itself.
    return q.canonicalize_roundoff && within_bounds(c) &&
        distance<=resolution(c) ? 0. : distance;
  };
  // Preflight the complete tuple before publishing a component. An outward
  // increment from a state already beyond its bound is attenuated to zero;
  // the accepted state itself is preserved for the caller's state audit.
  for (std::size_t c=0;c<q.components;++c) {
    if (!std::isfinite(q.values[c]) || !std::isfinite(q.lower[c]) ||
        !std::isfinite(q.upper[c]) || q.lower[c]>q.upper[c]) return report;
    for(unsigned d=0;d<3;++d)
      if(!std::isfinite(q.gradients[3*c+d])) return report;
    const double raw=increment(c);
    if(!std::isfinite(raw) || !std::isfinite(raw*density_rate)) return report;
    const double delta=canonical_increment(c,raw);
    if(delta>0 && q.values[c]+delta>q.upper[c])
      report.attenuation=std::min(report.attenuation,
          std::max(0.,available_distance(c,q.upper[c]-q.values[c])/delta));
    else if(delta<0 && q.values[c]+delta<q.lower[c])
      report.attenuation=std::min(report.attenuation,
          std::max(0.,available_distance(c,q.values[c]-q.lower[c])/(-delta)));
  }
  for(std::size_t c=0;c<q.components;++c)
    out[c]=report.attenuation*canonical_increment(c,increment(c))*density_rate;
  report.status=portable::Status::success;
  return report;
}
Workspace::Workspace(std::size_t ns, std::size_t fields, bool deterministic)
    : deterministic_(deterministic), capacity_(checked_capacity(ns, fields, deterministic)), field_capacity_(fields),
      wiener_(fields), final_densities_(fields), candidate_(fields * (ns + 1)),
      transported_(fields * (ns + 1)), means_(ns + 1), variances_(ns + 1),
      next_y_(ns), species_delta_(ns), mean_species_delta_(ns), mean_fraction_delta_(ns) {}
Report Workspace::advance(const Request &q) noexcept {
  Report r;
  const auto &a = q.accepted;
  const auto ns = a.species, n = a.fields, c = ns + 1;
  const bool valid_borrow = !a.owner || a.owner->valid(a);
  ++generation_;
  if (!valid_borrow) {
    r.status = portable::Status::stale_revision;
    return r;
  }
  if (a.revision != q.expected_revision || a.revision.algorithm_version != 1 ||
      q.random.accepted_step != a.revision.accepted_step) {
    r.status = portable::Status::stale_revision;
    return r;
  }
  if (ns > capacity_ || n > field_capacity_) {
    r.status = portable::Status::capacity_exceeded;
    return r;
  }
  if (ns == 0 || !valid_field_count(n) || !a.values || !q.identity ||
      q.identity->species.size() != ns ||
      a.composition_fingerprint != q.identity->fingerprint ||
      !std::isfinite(q.turbulent_diffusivity_m2_s) ||
      q.turbulent_diffusivity_m2_s < 0 ||
      iem_factor(q.dt_s, q.mixing_time_s, q.tcr_control, r.relaxation_factor) !=
          portable::Status::success)
    return r;
  for (const auto &s : q.identity->species)
    if (!std::isfinite(s.molecular_weight_kg_per_kmol) ||
        s.molecular_weight_kg_per_kmol <= 0 ||
        s.element_counts.size() != q.identity->element_count)
      return r;
  const auto w = balanced_wiener(n, q.dt_s, q.random, wiener_.data(), wiener_.size());
  if (w != portable::Status::success)
    return r;
  const double amplitude = std::sqrt(2 * q.turbulent_diffusivity_m2_s);
  for (std::size_t f = 0; f < n; ++f) {
    r.failure_field = f;
    if (!fraction_tuple(a.values + f * c, ns))
      return r;
    for (std::size_t j = 0; j < c; ++j) {
      r.failure_component = j;
      const auto k = f * c + j;
      if (!std::isfinite(a.values[k]))
        return r;
      const double rate = q.deterministic_rates ? q.deterministic_rates[k] : 0;
      if (!std::isfinite(rate))
        return r;
      double value = a.values[k] + q.dt_s * rate;
      if (amplitude != 0 && q.gradients)
        for (unsigned d = 0; d < 3; ++d) {
          const double g = q.gradients[3 * k + d];
          if (!std::isfinite(g))
            return r;
          value += amplitude * g * wiener_[f][d];
        }
      if (!std::isfinite(value))
        return r;
      transported_[k] = value;
    }
    if (!fraction_tuple(transported_.data() + f * c, ns)) {
      r.status = portable::Status::conservation_failure;
      return r;
    }
  }
  for (std::size_t j = 0; j < c; ++j) {
    double mean = 0;
    for (std::size_t f = 0; f < n; ++f)
      mean += transported_[f * c + j] / double(n);
    if (!std::isfinite(mean))
      return r;
    means_[j] = mean;
    double sum = 0, var = 0;
    for (std::size_t f = 0; f < n; ++f) {
      const auto k = f * c + j;
      const double old = transported_[k];
      const double v = r.relaxation_factor == 1
                           ? old
                           : std::fma(r.relaxation_factor, old - mean, mean);
      if (!std::isfinite(v))
        return r;
      candidate_[k] = v;
      sum += v / double(n);
      var += (v - mean) * (v - mean) / double(n);
    }
    r.max_mean_residual = std::max(r.max_mean_residual, std::abs(sum - mean));
    variances_[j] = var;
    if (!std::isfinite(var) ||
        std::abs(sum - mean) > 2e-12 + 2e-12 * std::abs(mean)) {
      r.status = portable::Status::conservation_failure;
      return r;
    }
  }
  for (std::size_t f = 0; f < n; ++f)
    if (!fraction_tuple(candidate_.data() + f * c, ns)) {
      r.status = portable::Status::conservation_failure;
      return r;
    }
  // Check ensemble elements across mixing, not individual-field elements.
  for (std::size_t e = 0; e < q.identity->element_count; ++e) {
    double before = 0, after = 0;
    for (std::size_t f = 0; f < n; ++f)
      for (std::size_t s = 0; s < ns; ++s) {
        const auto &id = q.identity->species[s];
        const double z = double(id.element_counts[e]) /
                         id.molecular_weight_kg_per_kmol / double(n);
        before += transported_[f * c + s] * z;
        after += candidate_[f * c + s] * z;
      }
    r.max_element_residual =
        std::max(r.max_element_residual, std::abs(after - before));
    if (!std::isfinite(after) ||
        std::abs(after - before) > 2e-12 + 2e-12 * std::abs(before)) {
      r.status = portable::Status::conservation_failure;
      return r;
    }
  }
  r.status = portable::Status::success;
  r.candidate = a;
  r.candidate.values = candidate_.data();
  r.candidate.owner = this;
  r.candidate.generation = generation_;
  r.means = means_.data();
  r.variances = variances_.data();
  return r;
}
Report Workspace::recenter(const View& input,const double* target) noexcept {
  Report report;
  report.model_identity=0x4553465245430001ULL;
  const bool borrowed=!input.owner || input.owner->valid(input);
  ++generation_;
  if(!borrowed || input.revision.algorithm_version!=1) {
    report.status=portable::Status::stale_revision;return report;
  }
  const auto ns=input.species,n=input.fields,stride=ns+1;
  if(ns>capacity_ || n>field_capacity_) {report.status=portable::Status::capacity_exceeded;return report;}
  if(!ns || !valid_population(n) || !input.values || !target ||
      !fraction_tuple(target,ns) || !std::isfinite(target[ns])) return report;
  for(std::size_t f=0;f<n;++f)
    if(!fraction_tuple(input.values+f*stride,ns) ||
        !std::isfinite(input.values[f*stride+ns])) return report;
  const double target_h=target[ns];
  std::copy_n(target,ns,next_y_.begin());
  const auto target_value=[&](std::size_t c) noexcept {
    return c==ns ? target_h : next_y_[c];
  };
  for(std::size_t c=0;c<stride;++c) {
    double mean=0;
    for(std::size_t f=0;f<n;++f) mean+=input.values[f*stride+c]/double(n);
    if(!std::isfinite(mean)) return report;
    means_[c]=mean;
  }
  double factor=1;
  for(std::size_t f=0;f<n;++f) for(std::size_t c=0;c<ns;++c) {
    const double deviation=input.values[f*stride+c]-means_[c];
    if(deviation<0 && target_value(c)+deviation<0)
      factor=std::min(factor,target_value(c)/(-deviation));
    else if(deviation>0 && target_value(c)+deviation>1)
      factor=std::min(factor,(1-target_value(c))/deviation);
  }
  if(factor>0 && factor<1) factor=std::nextafter(factor,0.);
  report.relaxation_factor=factor;
  for(std::size_t c=0;c<stride;++c) {
    double mean=0,variance=0;
    for(std::size_t f=0;f<n;++f) {
      const auto i=f*stride+c;
      const double value=std::fma(factor,input.values[i]-means_[c],target_value(c));
      if(!std::isfinite(value)) return report;
      candidate_[i]=value;mean+=value/double(n);
      variance+=(value-target_value(c))*(value-target_value(c))/double(n);
    }
    report.max_mean_residual=std::max(report.max_mean_residual,std::abs(mean-target_value(c)));
    if(!std::isfinite(variance) || std::abs(mean-target_value(c))>2e-12*std::max(1.,std::abs(target_value(c)))) {
      report.status=portable::Status::conservation_failure;return report;
    }
    means_[c]=mean;variances_[c]=variance;
  }
  for(std::size_t f=0;f<n;++f) if(!fraction_tuple(candidate_.data()+f*stride,ns)) {
    report.status=portable::Status::conservation_failure;return report;
  }
  report.status=portable::Status::success;
  report.candidate=input;report.candidate.values=candidate_.data();
  report.candidate.owner=this;report.candidate.generation=generation_;
  report.means=means_.data();report.variances=variances_.data();
  return report;
}
Report Workspace::react(const ReactionRequest &q,
                        portable::GasAdvanceProvider &provider) noexcept {
  Report r;
  r.model_identity = q.intervals == ReactionIntervals::full
      ? 0x4553465245410002ULL : 0x4553465245410001ULL;
  const auto &a = q.accepted;
  const auto ns = a.species, n = a.fields, c = ns + 1;
  const bool valid_borrow = !a.owner || a.owner->valid(a);
  ++generation_;
  if (!valid_borrow || a.revision != q.expected_revision ||
      a.revision.algorithm_version != 1) {
    r.status = portable::Status::stale_revision;
    return r;
  }
  if (ns > capacity_ || n > field_capacity_) {
    r.status = portable::Status::capacity_exceeded;
    return r;
  }
  if (ns == 0 || !valid_population(n) || !a.values || !q.chemistry_identity ||
      !q.gas_identity || !q.pressures_pa || !q.initial_densities_kg_per_m3 ||
      !std::isfinite(q.start_time_s) || q.start_time_s < 0 ||
      !std::isfinite(q.duration_s) || q.duration_s <= 0 ||
      !std::isfinite(q.start_time_s + q.duration_s) ||
      q.start_time_s + q.duration_s <= q.start_time_s ||
      (q.intervals != ReactionIntervals::full &&
       q.intervals != ReactionIntervals::two_halves))
    return r;
  const unsigned intervals = q.intervals == ReactionIntervals::full ? 1 : 2;
  const double interval = q.duration_s / intervals;
  if (!(interval > 0) || q.start_time_s + interval <= q.start_time_s)
    return r;
  const auto &id = *q.chemistry_identity;
  const auto &gas = *q.gas_identity;
  if (!portable::same_gas_identity(gas, provider.gas_identity())) {
    r.status = portable::Status::identity_mismatch;
    return r;
  }
  if (a.composition_fingerprint != id.fingerprint ||
      gas.closure_fingerprint != id.fingerprint ||
      gas.composition_fingerprint == 0 || gas.mechanism_sha256.empty() ||
      gas.phase.empty() || gas.enthalpy_reference.empty() ||
      id.species.size() != ns || gas.species_names.size() != ns ||
      gas.molecular_weights_kg_per_kmol.size() != ns ||
      gas.element_names.size() != id.element_count ||
      gas.element_counts.size() != ns * id.element_count) {
    r.status = portable::Status::identity_mismatch;
    return r;
  }
  for (std::size_t s = 0; s < ns; ++s) {
    const auto &si = id.species[s];
    if (!std::isfinite(si.molecular_weight_kg_per_kmol) ||
        si.molecular_weight_kg_per_kmol <= 0 ||
        !std::isfinite(si.formation_enthalpy_j_per_kg) ||
        si.element_counts.size() != id.element_count ||
        gas.molecular_weights_kg_per_kmol[s] !=
            si.molecular_weight_kg_per_kmol) {
      r.status = portable::Status::identity_mismatch;
      return r;
    }
    for (std::size_t e = 0; e < id.element_count; ++e)
      if (gas.element_counts[s * id.element_count + e] !=
          si.element_counts[e]) {
        r.status = portable::Status::identity_mismatch;
        return r;
      }
  }
  const auto near = [](double x, double y) {
    return std::isfinite(x) && std::isfinite(y) &&
           std::abs(x - y) <= 1e-10 + 2e-12 * std::abs(y);
  };
  std::fill(mean_species_delta_.begin(), mean_species_delta_.end(), 0.0);
  for (std::size_t f = 0; f < n; ++f) {
    r.failure_field = f;
    if (!fraction_tuple(a.values + f * c, ns) ||
        !std::isfinite(a.values[f * c + ns]) ||
        !std::isfinite(q.pressures_pa[f]) || q.pressures_pa[f] <= 0 ||
        !std::isfinite(q.initial_densities_kg_per_m3[f]) ||
        q.initial_densities_kg_per_m3[f] <= 0)
      return r;
    for (std::size_t j = 0; j < c; ++j)
      transported_[f * c + j] = a.values[f * c + j];
  }
  for (std::size_t f = 0; f < n; ++f) {
    r.failure_field = f;
    double density = q.initial_densities_kg_per_m3[f];
    for (unsigned part = 0; part < intervals; ++part) {
      portable::GasAdvanceQuery advance{
          {a.revision, gas.composition_fingerprint,
           portable::GasStateCoordinates::pressure_enthalpy, q.pressures_pa[f],
           transported_[f * c + ns], 0, transported_.data() + f * c, ns},
          q.start_time_s + double(part) * interval, interval};
      portable::GasAdvanceOutput out{
          {}, next_y_.data(), species_delta_.data(), ns};
      ++r.chemistry_call_count;
      const auto status = provider.advance_gas(advance, out);
      if (status != portable::Status::success) {
        r.status = status;
        return r;
      }
      const auto &sample = out.final_sample;
      if (sample.revision != a.revision ||
          sample.composition_fingerprint != gas.composition_fingerprint ||
          !near(sample.pressure_pa, q.pressures_pa[f]) ||
          !near(sample.enthalpy_j_per_kg, advance.state.enthalpy_j_per_kg) ||
          !std::isfinite(sample.density_kg_per_m3) ||
          sample.density_kg_per_m3 <= 0 ||
          !std::isfinite(sample.temperature_k) || sample.temperature_k <= 0 ||
          !std::isfinite(sample.cp_j_per_kg_k) || sample.cp_j_per_kg_k <= 0 ||
          out.completed_duration_s != advance.duration_s ||
          out.final_mass_fractions != next_y_.data() ||
          out.integrated_species_density_delta_kg_per_m3 !=
              species_delta_.data() ||
          out.capacity != ns || !fraction_tuple(next_y_.data(), ns)) {
        r.status = portable::Status::provider_failure;
        return r;
      }
      double heat = 0, mass = 0;
      for (std::size_t s = 0; s < ns; ++s) {
        r.failure_component = s;
        const double expected =
            density * (next_y_[s] - transported_[f * c + s]);
        if (!near(species_delta_[s], expected)) {
          r.status = portable::Status::conservation_failure;
          return r;
        }
        heat -= id.species[s].formation_enthalpy_j_per_kg * species_delta_[s];
        mass += species_delta_[s];
      }
      if (!near(mass, 0) || !near(out.integrated_heat_release_j_per_m3, heat)) {
        r.status = portable::Status::conservation_failure;
        return r;
      }
      for (std::size_t e = 0; e < id.element_count; ++e) {
        double delta = 0;
        for (std::size_t s = 0; s < ns; ++s) {
          delta += species_delta_[s] * double(id.species[s].element_counts[e]) /
                   id.species[s].molecular_weight_kg_per_kmol;
        }
        if (!std::isfinite(delta) || (!q.observe_element_balance && !near(delta, 0))) {
          r.status = portable::Status::conservation_failure;
          return r;
        }
      }
      for (std::size_t s = 0; s < ns; ++s) {
        mean_species_delta_[s] += species_delta_[s] / double(n);
        if (!std::isfinite(mean_species_delta_[s])) {
          r.status = portable::Status::conservation_failure;
          return r;
        }
        transported_[f * c + s] = next_y_[s];
      }
      // Closed chemistry conserves its PH enthalpy coordinate exactly; the
      // validated EOS round-trip must not inject floating-point drift.
      density = sample.density_kg_per_m3;
      r.ensemble_heat_release_j_per_m3 += heat / double(n);
    }
    final_densities_[f] = density;
  }
  for (std::size_t j = 0; j < c; ++j) {
    double mean = 0, var = 0;
    for (std::size_t f = 0; f < n; ++f)
      mean += transported_[f * c + j] / double(n);
    for (std::size_t f = 0; f < n; ++f) {
      const double d = transported_[f * c + j] - mean;
      var += d * d / double(n);
      candidate_[f * c + j] = transported_[f * c + j];
    }
    if (!std::isfinite(mean) || !std::isfinite(var) ||
        !std::isfinite(r.ensemble_heat_release_j_per_m3))
      return r;
    means_[j] = mean;
    variances_[j] = var;
  }
  r.status = portable::Status::success;
  r.candidate = a;
  r.candidate.values = candidate_.data();
  r.candidate.owner = this;
  r.candidate.generation = generation_;
  r.means = means_.data();
  r.variances = variances_.data();
  for (std::size_t s=0; s<ns; ++s) {
    long double delta=0;
    for (std::size_t f=0; f<n; ++f)
      delta+=(static_cast<long double>(candidate_[f*c+s])-a.values[f*c+s])/n;
    mean_fraction_delta_[s]=static_cast<double>(delta);
  }
  r.mean_integrated_species_density_delta_kg_per_m3 = mean_species_delta_.data();
  r.mean_integrated_mass_fraction_delta = mean_fraction_delta_.data();
  r.final_densities_kg_per_m3 = final_densities_.data();
  return r;
}
} // namespace hundun::v04::esf::detail
