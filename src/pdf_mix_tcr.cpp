// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09

#include "pdf_mix_tcr_detail.hpp"
#include "pdf_count_detail.hpp"

#include <algorithm>
#include <cassert>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>

namespace hundun::tcr::detail {

// Signed-root continuation and reaction statistics.

// The signed-root equations follow comb_tcr_algebra at 8ffdf2b.

namespace {
constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();
bool close(double a, double b) noexcept {
  return std::isfinite(a) && std::isfinite(b) &&
         std::abs(a - b) <= tolerance + tolerance * std::abs(b);
}
bool valid_sign(int s) noexcept { return s == -1 || s == 1; }
} // namespace
AlgebraReport algebra(AlgebraInput a, int sign) noexcept {
  AlgebraReport r;
  if (!std::isfinite(a.eta) || a.eta < 0 || a.eta > 1 ||
      !std::isfinite(a.rate_ratio) || a.rate_ratio < 0 ||
      (sign != 0 && !valid_sign(sign)))
    return r;
  const double d = 1 - 4 * a.eta * (1 - a.eta) * a.rate_ratio;
  r.discriminant = d;
  if (!std::isfinite(d))
    return r;
  if (d < 0) {
    r.status = Status::negative_discriminant;
    return r;
  }
  const double denominator = 2 * (1 - a.eta);
  if (std::abs(denominator) <= tolerance) {
    r.status = Status::weak_denominator;
    return r;
  }
  if (d <= tolerance) {
    r.status = Status::fold_unresolved;
    return r;
  }
  const double s = std::sqrt(d);
  // Rationalized lower root retains eta*R as R -> 0. This is algebraic
  // evaluation of the same equation, not clipping or an alternate model.
  r.roots = {2 * a.eta * a.rate_ratio / (1 + s), (1 + s) / denominator};
  for (unsigned i = 0; i < 2; ++i) {
    r.admissible[i] =
        std::isfinite(r.roots[i]) && r.roots[i] >= 0 && r.roots[i] <= 1;
    r.admissible_count += r.admissible[i] ? 1 : 0;
  }
  if (r.admissible_count == 0) {
    r.status = Status::no_admissible_root;
    return r;
  }
  if (sign == 0 && r.admissible_count == 2) {
    r.status = Status::branch_required;
    return r;
  }
  if (sign == 0)
    sign = r.admissible[0] ? -1 : 1;
  const unsigned index = sign < 0 ? 0 : 1;
  if (!r.admissible[index]) {
    r.status = Status::branch_crossing;
    return r;
  }
  r.status = Status::success;
  r.selected_sign = sign;
  r.signed_root = sign * s;
  r.control = r.roots[index];
  return r;
}
Statistics statistics(const double *scalar, const double *rates,
                      std::size_t n) noexcept {
  Statistics r;
  r.count = n;
  if (!scalar || !rates || !esf::valid_field_count(n))
    return r;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(scalar[i]) || !std::isfinite(rates[i]))
      return r;
    r.scalar_mean += scalar[i] / double(n);
    r.rate_mean += rates[i] / double(n);
  }
  for (std::size_t i = 0; i < n; ++i) {
    const double dx = scalar[i] - r.scalar_mean;
    r.scalar_variance += dx * dx / double(n);
    r.scalar_rate_covariance += dx * (rates[i] - r.rate_mean) / double(n);
  }
  if (!std::isfinite(r.scalar_mean) || !std::isfinite(r.rate_mean) ||
      !std::isfinite(r.scalar_variance) ||
      !std::isfinite(r.scalar_rate_covariance))
    return r;
  r.status = Status::success;
  r.minimal_pair_limited = n == 2;
  return r;
}
MappingReport map_statistics(const Statistics &s,
                             const StatisticsMappingProvider &p) noexcept {
  if (s.status != Status::success || !std::isfinite(s.scalar_mean) ||
      !std::isfinite(s.scalar_variance) || s.scalar_variance < 0 ||
      !std::isfinite(s.rate_mean) || !std::isfinite(s.scalar_rate_covariance) ||
      !esf::valid_field_count(s.count))
    return {Status::statistics_unavailable};
  auto r = p.map(s);
  if (r.status != Status::success)
    return r;
  if (r.mapping_identity == 0 || !std::isfinite(r.input.eta) ||
      !std::isfinite(r.input.rate_ratio))
    return {Status::mapping_unavailable};
  return r;
}
MappingReport
ideal_gas_reactant_mole_fraction(const ReactantMappingInput &q) noexcept {
  MappingReport r;
  if (q.revision != q.expected_revision || q.revision.algorithm_version != 1) {
    r.status = Status::stale_revision;
    return r;
  }
  if (q.composition_fingerprint == 0 ||
      q.composition_fingerprint != q.rate_composition_fingerprint ||
      !q.mean_mass_fractions || !q.molecular_weights_kg_per_kmol ||
      !q.reactant_indices || !q.field_progress_rates || q.species_count == 0 ||
      q.reactant_count == 0 || q.reactant_count > q.species_count ||
      !esf::valid_field_count(q.field_count) ||
      !std::isfinite(q.psr_progress_rate) ||
      !std::isfinite(q.weak_rate_absolute_threshold) ||
      q.weak_rate_absolute_threshold <= 0)
    return r;
  if (std::abs(q.psr_progress_rate) <= q.weak_rate_absolute_threshold) {
    r.status = Status::weak_denominator;
    return r;
  }
  double sum_y = 0, moles = 0, reactant_moles = 0, mean_rate = 0;
  for (std::size_t s = 0; s < q.species_count; ++s) {
    const double y = q.mean_mass_fractions[s],
                 w = q.molecular_weights_kg_per_kmol[s];
    if (!std::isfinite(y) || y < 0 || y > 1 || !std::isfinite(w) || w <= 0)
      return r;
    sum_y += y;
    moles += y / w;
  }
  if (!close(sum_y, 1) || !std::isfinite(moles) || moles <= 0)
    return r;
  for (std::size_t i = 0; i < q.reactant_count; ++i) {
    const auto s = q.reactant_indices[i];
    if (s >= q.species_count)
      return r;
    for (std::size_t j = 0; j < i; ++j)
      if (s == q.reactant_indices[j])
        return r;
  }
  // Canonical species order also makes an all-species set yield eta=1
  // without a clamp, independent of the supplied index ordering.
  for (std::size_t s = 0; s < q.species_count; ++s)
    for (std::size_t i = 0; i < q.reactant_count; ++i)
      if (s == q.reactant_indices[i])
        reactant_moles +=
            q.mean_mass_fractions[s] / q.molecular_weights_kg_per_kmol[s];
  for (std::size_t f = 0; f < q.field_count; ++f) {
    if (!std::isfinite(q.field_progress_rates[f]))
      return r;
    mean_rate += q.field_progress_rates[f] / double(q.field_count);
  }
  if (!std::isfinite(mean_rate) ||
      (mean_rate != 0 &&
       std::signbit(mean_rate) != std::signbit(q.psr_progress_rate)))
    return r;
  r.input = {reactant_moles / moles, mean_rate / q.psr_progress_rate};
  if (!std::isfinite(r.input.eta) || r.input.eta < 0 || r.input.eta > 1 ||
      !std::isfinite(r.input.rate_ratio))
    return {};
  r.status = Status::success;
  r.mapping_identity = kReactantMoleFractionMappingIdentity;
  return r;
}
bool valid_history(const History &h) noexcept {
  if (h.revision.algorithm_version != 1)
    return false;
  if (!h.initialized)
    return h.branch_sign == 0 && h.signed_root == 0 && h.control == 0 &&
           h.mapping_identity == 0 && h.input.eta == 0 &&
           h.input.rate_ratio == 0 && h.initialization_sign == 0 &&
           h.fold_count == 0;
  if (!valid_sign(h.initialization_sign))
    return false;
  if (h.fold_count != 0 &&
      (algebra(h.last_fold).status != Status::fold_unresolved ||
       h.last_fold_base_revision.algorithm_version != 1 ||
       h.last_fold_base_revision.accepted_step > h.revision.accepted_step ||
       h.last_fold_base_revision.input_revision > h.revision.input_revision))
    return false;
  const auto a = algebra(h.input, h.branch_sign);
  return h.mapping_identity != 0 && a.status == Status::success &&
         close(h.signed_root, a.signed_root) && close(h.control, a.control);
}
Trial prepare(const History &h, const TrialRequest &q) noexcept {
  Trial r;
  r.base_revision = h.revision;
  r.mode = q.mode;
  r.request = q;
  if (h.revision != q.expected_revision) {
    r.status = Status::stale_revision;
    return r;
  }
  if (!valid_history(h)) {
    r.status = Status::invalid_input;
    return r;
  }
  if (q.mode != Mode::off && q.mode != Mode::shadow &&
      q.mode != Mode::experimental && q.mode != Mode::validated)
    return r;
  if (q.mode == Mode::validated) {
    r.status = Status::scientific_evidence_unavailable;
    return r;
  }
  if (q.mode == Mode::off) {
    r.status = Status::success;
    r.available = true;
    r.candidate = h;
    return r;
  }
  if (q.mapping.status != Status::success || q.mapping.mapping_identity == 0) {
    r.status = q.mapping.status == Status::success ? Status::mapping_unavailable
                                                   : q.mapping.status;
    if (q.mode == Mode::shadow) {
      r.available = true;
      r.candidate = h;
    }
    return r;
  }
  if (h.initialized && h.mapping_identity != q.mapping.mapping_identity) {
    r.status = Status::mapping_unavailable;
    return r;
  }
  int sign = h.initialized ? h.branch_sign : q.initialization_sign;
  if (h.initialized && q.initialization_sign != 0) {
    r.status = Status::branch_crossing;
    return r;
  }
  if (q.fold.supplied) {
    const auto fold = algebra(q.fold.at_fold);
    // Source-control continuation holds eta fixed; departure sign is explicit.
    if (!h.initialized || q.fold.base_revision != h.revision ||
        !valid_sign(q.fold.departure_sign) ||
        fold.status != Status::fold_unresolved ||
        !close(q.fold.at_fold.eta, h.input.eta) ||
        !close(q.mapping.input.eta, h.input.eta)) {
      r.status = Status::branch_crossing;
      return r;
    }
    sign = q.fold.departure_sign;
  }
  r.observed = algebra(q.mapping.input, sign);
  r.status = r.observed.status;
  if (r.status != Status::success) {
    if (q.mode == Mode::shadow) {
      r.available = true;
      r.candidate = h;
    }
    return r;
  }
  r.candidate = h;
  r.candidate.initialized = true;
  r.candidate.input = q.mapping.input;
  r.candidate.signed_root = r.observed.signed_root;
  r.candidate.control = r.observed.control;
  r.candidate.branch_sign = r.observed.selected_sign;
  r.candidate.mapping_identity = q.mapping.mapping_identity;
  if (!h.initialized)
    r.candidate.initialization_sign = r.observed.selected_sign;
  if (q.fold.supplied) {
    if (h.fold_count == std::numeric_limits<std::uint64_t>::max()) {
      r.status = Status::invalid_input;
      return r;
    }
    r.candidate.fold_count = h.fold_count + 1;
    r.candidate.last_fold = q.fold.at_fold;
    r.candidate.last_fold_base_revision = h.revision;
  }
  r.available = true;
  r.feedback = q.mode == Mode::experimental;
  r.mixer_control = r.feedback ? r.observed.control : 1;
  return r;
}
Trial accept(const History &h, const Trial &t,
             portable::Revision next) noexcept {
  Trial r;
  if (!t.available || !valid_history(h) || !valid_history(t.candidate) ||
      h.revision != t.base_revision || t.candidate.revision != h.revision ||
      next.algorithm_version != 1 ||
      h.revision.accepted_step == std::numeric_limits<std::uint64_t>::max() ||
      next.accepted_step != h.revision.accepted_step + 1 ||
      next.input_revision <= h.revision.input_revision) {
    r.status = Status::stale_revision;
    return r;
  }
  const auto checked = prepare(h, t.request);
  if (!checked.available ||
      checked.candidate.branch_sign != t.candidate.branch_sign ||
      checked.candidate.control != t.candidate.control ||
      checked.candidate.signed_root != t.candidate.signed_root ||
      checked.candidate.input.eta != t.candidate.input.eta ||
      checked.candidate.input.rate_ratio != t.candidate.input.rate_ratio ||
      checked.candidate.mapping_identity != t.candidate.mapping_identity ||
      checked.candidate.fold_count != t.candidate.fold_count) {
    r.status = Status::invalid_input;
    return r;
  }
  r = checked;
  r.candidate.revision = next;
  return r;
}
Trial restore(const History &snapshot, portable::Revision expected) noexcept {
  Trial r;
  if (snapshot.revision != expected) {
    r.status = Status::stale_revision;
    return r;
  }
  if (!valid_history(snapshot))
    return r;
  r.status = Status::success;
  r.available = true;
  r.base_revision = expected;
  r.candidate = snapshot;
  return r;
}
MixReport mix(const History &h, const TrialRequest &t, esf::detail::Request q,
              esf::detail::Workspace &workspace) noexcept {
  MixReport r;
  r.tcr = prepare(h, t);
  if (!r.tcr.available)
    return r;
  if (q.expected_revision != h.revision) {
    r.tcr.status = Status::stale_revision;
    r.tcr.available = false;
    return r;
  }
  q.tcr_control = r.tcr.mixer_control;
  r.esf = workspace.advance(q);
  r.available = r.esf.status == portable::Status::success;
  if (!r.available)
    r.tcr.available = false;
  return r;
}

// Dynamic species control and density-weighted filtering.

bool SpeciesControl::neighbor_completion() const noexcept {
  return available && state == SpeciesControlState::similar;
}

SpeciesControl cdphyso_species_control(double eta, double pdf, double psr,
                                       double weak) noexcept {
  SpeciesControl out;
  if (!std::isfinite(eta) || !std::isfinite(pdf) || !std::isfinite(psr) ||
      !std::isfinite(weak) || weak <= 0) return out;
  pdf = std::abs(pdf);
  psr = std::abs(psr);
  if (pdf <= weak && psr <= weak) {
    out.available = true;
    return out;
  }
  out.rate_ratio = pdf / std::max(psr, weak);
  if (!std::isfinite(out.rate_ratio)) return out;
  if (psr <= weak) {
    out.state = SpeciesControlState::similar;
    out.effective = out.selected = 0;
  } else {
    eta = std::clamp(eta, 1e-6, 1 - 1e-6);
    const double discriminant = 1 - (4 * eta * (1 - eta)) * out.rate_ratio;
    if (discriminant >= 0) {
      // Rationalized small root retains trace-reaction precision.
      out.selected = (2 * eta * out.rate_ratio) / (1 + std::sqrt(discriminant));
      out.state = SpeciesControlState::direct;
    } else {
      const double inverse = 1 / out.rate_ratio;
      const double projected = inverse / (2 * (1 + std::sqrt(std::max(0., 1 - inverse))));
      eta = std::clamp(projected, 1e-6, 1 - 1e-6);
      out.selected = 1 / (2 * (1 - eta));
      out.state = SpeciesControlState::projected;
    }
    out.effective = std::clamp(out.selected, 1e-4, 1.);
  }
  out.available = std::isfinite(out.selected);
  return out;
}
bool dynamic_filter_moments(const DynamicFilterDonor *donors, unsigned count,
    DynamicFilterMoments &moments) noexcept {
  if (!donors || count == 0 || count > 8) return false;
  DynamicFilterMoments m;
  double mass{};
  std::array<double,3> gradient{};
  for (unsigned i=0;i<count;++i) {
    const auto &d=donors[i];
    if (!std::isfinite(d.density) || d.density<=0 ||
        !std::isfinite(d.volume) || d.volume<=0 || !std::isfinite(d.scalar)) return false;
    const double w=d.density*d.volume;
    mass+=w;
    m.density+=d.density*w;
    m.delta_squared+=d.density*std::pow(d.volume,5./3.);
    m.scalar+=w*d.scalar;
    m.density_scalar_squared+=d.density*w*d.scalar*d.scalar;
    double g2{};
    for (unsigned axis=0;axis<3;++axis) {
      if (!std::isfinite(d.gradient[axis])) return false;
      gradient[axis]+=w*d.gradient[axis];
      g2+=d.gradient[axis]*d.gradient[axis];
    }
    m.density_delta_squared_gradient_squared+=
        d.density*d.density*std::pow(d.volume,5./3.)*g2;
  }
  if (!std::isfinite(mass) || mass<=0) return false;
  m.density=1e6*m.density/mass;
  m.delta_squared/=mass;
  m.scalar/=mass;
  m.density_scalar_squared=1e6*m.density_scalar_squared/mass;
  m.density_delta_squared_gradient_squared=1e6*m.density_delta_squared_gradient_squared/mass;
  for (double g:gradient) m.gradient_squared+=(g/mass)*(g/mass);
  for (double v:{m.density,m.delta_squared,m.scalar,m.density_scalar_squared,
      m.density_delta_squared_gradient_squared,m.gradient_squared})
    if (!std::isfinite(v)) return false;
  // Evaluate E[rho Y^2] - E[rho] E[Y]^2 about the donor
  // reference and weighted mean. Uniform scalars then produce exact zero,
  // rather than cancellation between two finite background moments.
  long double weight{}, rho_sum{}, delta_sum{};
  const long double reference=donors[0].scalar;
  for(unsigned i=0;i<count;++i) {
    const auto &d=donors[i];
    const long double w=static_cast<long double>(d.density)*d.volume;
    weight+=w;rho_sum+=w*d.density;
    delta_sum+=w*(static_cast<long double>(d.scalar)-reference);
  }
  const long double rho_mean=rho_sum/weight, delta_mean=delta_sum/weight;
  long double difference{};
  for(unsigned i=0;i<count;++i) {
    const auto &d=donors[i];
    const long double w=static_cast<long double>(d.density)*d.volume;
    const long double dy=(static_cast<long double>(d.scalar)-reference)-delta_mean;
    difference+=w*(d.density*dy*dy+
        2*(reference+delta_mean)*(d.density-rho_mean)*dy);
  }
  m.scalar_difference=static_cast<double>(1e6L*difference/weight);
  m.centered_scalar_difference=true;
  if(!std::isfinite(m.scalar_difference))return false;
  moments=m;
  return true;
}
DynamicFilterProducts dynamic_filter_products(const DynamicFilterMoments &v) noexcept {
  for (double x : {v.density, v.delta_squared, v.gradient_squared,
                   v.density_delta_squared_gradient_squared,
                   v.density_scalar_squared, v.scalar})
    if (!std::isfinite(x)) return {};
  if (v.density <= 0 || v.delta_squared <= 0 || v.gradient_squared < 0 ||
      v.density_delta_squared_gradient_squared < 0 || v.density_scalar_squared < 0)
    return {};
  const double l = std::abs(v.centered_scalar_difference ? v.scalar_difference :
      v.density_scalar_squared - v.density * v.scalar * v.scalar);
  const double m = std::abs(v.density * v.delta_squared * v.gradient_squared -
                             v.density_delta_squared_gradient_squared);
  if (!std::isfinite(l) || !std::isfinite(m)) return {};
  // The reference formula bounds each donor's products before its second
  // spatial filter; retain that weighting as part of this model identity.
  const double scale = std::max({1., l, m});
  const double ls = l / scale, ms = m / scale;
  return {true, ms * ms, ls * ms};
}
double dynamic_cd_from_products(double m2, double lm) noexcept {
  if (!std::isfinite(m2) || !std::isfinite(lm) || m2 < 0 || lm < 0)
    return std::numeric_limits<double>::quiet_NaN();
  if (lm <= 0 || m2 <= 0) return 2.;
  const double denominator = std::max(lm, 1e-30);
  const double ratio = m2 >= 64 * denominator ? 64 : m2 / denominator;
  if (ratio < .1) return 2.;
  return std::clamp(ratio, 1., 16.);
}
double dynamic_group_cd(const std::array<double, 3> &groups,
                         MixingGroup group) noexcept {
  for (double c : groups)
    if (!std::isfinite(c) || c < 1 || c > 16)
      return std::numeric_limits<double>::quiet_NaN();
  const double c = group == MixingGroup::radical ? groups[2] :
      std::sqrt(groups[group == MixingGroup::product ? 0 : 1] * groups[2]);
  return std::clamp(c, 1., 10.);
}

// Accumulated rate windows and smoothing of the mixing coefficient.

Dyn711FlowTimes dyn711_flow_times(double k, double epsilon, double density,
    double molecular_viscosity) noexcept {
  if (!std::isfinite(k) || k < 0 || !std::isfinite(epsilon) || epsilon < 0 ||
      !std::isfinite(density) || density <= 0 ||
      !std::isfinite(molecular_viscosity) || molecular_viscosity <= 0) return {};
  if (epsilon == 0) {
    const double infinite = std::numeric_limits<double>::infinity();
    return {true, infinite, infinite, infinite};
  }
  const long double integral = static_cast<long double>(density) * k / epsilon;
  const long double kolmogorov = std::sqrt(
      static_cast<long double>(molecular_viscosity) / epsilon);
  // Separate square roots avoid an intermediate product overflow.
  const long double flow = std::sqrt(integral) * std::sqrt(kolmogorov);
  return {true, static_cast<double>(integral), static_cast<double>(kolmogorov),
          static_cast<double>(flow)};
}

Dyn711FlowTimes dyn711_resolved_flow_times(double k, double epsilon, double density,
    double molecular_viscosity, double kinematic_sgs_viscosity) noexcept {
  const auto raw = dyn711_flow_times(k, epsilon, density, molecular_viscosity);
  if (!raw.available || !std::isfinite(kinematic_sgs_viscosity) ||
      kinematic_sgs_viscosity < 0) return {};
  const double effective_viscosity = molecular_viscosity + density * kinematic_sgs_viscosity;
  if (!std::isfinite(effective_viscosity)) return {};
  return effective_viscosity == molecular_viscosity ?
      dyn711_flow_times(0, epsilon, density, molecular_viscosity) : raw;
}

Dyn711Tick dyn711_tick(Dyn711Clock c) noexcept {
  if (c.rate_intervals > 8 || c.cphi_count > 12 ||
      (c.cphi_count > 0 && c.cphi_count < 6)) return {};
  Dyn711Tick t;
  t.available = true;
  t.evaluate_rates = c.rate_intervals == 8;
  t.update_cphi = c.cphi_count <= 6;
  t.next = {t.evaluate_rates ? 0u : c.rate_intervals + 1,
            t.update_cphi ? c.cphi_count + 6 : c.cphi_count - 1,
            c.rates_initialized || t.evaluate_rates};
  return t;
}

Dyn711Control dyn711_species_control(double eta, double pdf, double psr,
    double chemical_time, double flow_time, double weak) noexcept {
  Dyn711Control out;
  if (!std::isfinite(eta) || eta < 0 || eta > 1 ||
      !std::isfinite(pdf) || !std::isfinite(psr) ||
      !std::isfinite(chemical_time) || chemical_time < 0 ||
      std::isnan(flow_time) || flow_time < 0 ||
      !std::isfinite(weak) || weak <= 0) return out;
  const long double e = eta, one_minus_e = 1 - e;
  long double ratio = std::abs(psr) <= weak ? 1 :
      static_cast<long double>(pdf) / psr;
  if (ratio <= 0) ratio = 1;
  if (eta > 0 && eta < 1)
    ratio = std::min(ratio, 1 / (4 * e * one_minus_e));
  const bool upper = ratio >= 1 &&
      static_cast<long double>(chemical_time) > 100.L * flow_time;
  long double selected;
  if (eta == 1) {
    // The quadratic becomes linear: kappa = ratio. The diverging upper root
    // is outside that equation's finite solution set.
    selected = ratio;
    out.linear_endpoint = true;
  } else {
    const auto root = std::sqrt(std::max(0.L, 1 - 4 * e * one_minus_e * ratio));
    selected = upper ? (1 + root) / (2 * one_minus_e) :
        (2 * e * ratio) / (1 + root);
    out.upper_branch = upper;
  }
  out.ratio = static_cast<double>(ratio);
  out.selected = static_cast<double>(selected);
  out.effective = std::min(1., out.selected);
  out.available = std::isfinite(out.ratio) && std::isfinite(out.selected);
  return out;
}

bool dyn711_advance_rate(const Dyn711RateState &accepted, Dyn711Clock clock,
    double dt, double pdf, double psr, double eta, double chemical_time,
    double flow_time, double weak, Dyn711RateState &candidate) noexcept {
  const auto tick = dyn711_tick(clock);
  if (!tick.available || !std::isfinite(dt) || dt <= 0 ||
      !std::isfinite(pdf) || !std::isfinite(psr) ||
      !std::isfinite(accepted.pdf_sum) || !std::isfinite(accepted.psr_sum) ||
      !std::isfinite(accepted.selected) || accepted.selected < 0 ||
      !std::isfinite(accepted.effective) ||
      accepted.effective != std::min(1., accepted.selected)) return false;
  auto next = accepted;
  if (tick.evaluate_rates) {
    const auto c = dyn711_species_control(eta, accepted.pdf_sum, accepted.psr_sum,
        chemical_time, flow_time, weak);
    if (!c.available) return false;
    next = {0, 0, c.selected, c.effective, c.upper_branch, c.linear_endpoint};
  } else {
    next.pdf_sum += dt * 1e5 * pdf;
    next.psr_sum += dt * 1e5 * psr;
    if (!clock.rates_initialized) {
      next.selected = next.effective = .2;
      next.upper_branch = next.linear_endpoint = false;
    }
    if (!std::isfinite(next.pdf_sum) || !std::isfinite(next.psr_sum)) return false;
  }
  candidate = next;
  return true;
}

DynamicFilterProducts dyn711_filter_products(const DynamicFilterMoments &v) noexcept {
  for (double x : {v.density, v.delta_squared, v.gradient_squared,
      v.density_delta_squared_gradient_squared, v.density_scalar_squared, v.scalar})
    if (!std::isfinite(x)) return {};
  if (v.density <= 0 || v.delta_squared <= 0 || v.gradient_squared < 0 ||
      v.density_delta_squared_gradient_squared < 0 || v.density_scalar_squared < 0)
    return {};
  const double l = std::abs(v.density_scalar_squared - v.density * v.scalar * v.scalar);
  const double m = std::abs(v.density * v.delta_squared * v.gradient_squared -
      v.density_delta_squared_gradient_squared);
  const double m2 = m * m, lm = l * m;
  return {std::isfinite(m2) && std::isfinite(lm), m2, lm};
}
double dyn711_filter_ratio(double m2, double lm) noexcept {
  if (!std::isfinite(m2) || !std::isfinite(lm) || m2 < 0 || lm < 0)
    return std::numeric_limits<double>::quiet_NaN();
  return m2 == 0 || lm == 0 ? -1 : m2 / lm;
}
double dyn711_select_cphi(const std::array<double, 3> &ratios) noexcept {
  for (double c : ratios)
    if (!std::isfinite(c)) return std::numeric_limits<double>::quiet_NaN();
  double c;
  if (ratios[2] > 1.5 && ratios[2] < 12) c = ratios[2];
  else if (ratios[1] > 1.5 && ratios[1] < 12) c = ratios[1];
  else if (ratios[0] > 1.5 && ratios[0] < 12) c = ratios[0];
  else {
    c = std::abs(ratios[2]-4) <= std::abs(ratios[1]-4) ? ratios[2] : ratios[1];
    if (std::abs(ratios[0]-4) < std::abs(c-4)) c = ratios[0];
  }
  return std::clamp(c <= 0 ? 2. : c, 1., 16.);
}
double dyn711_smooth_cphi(double centre, const std::array<double, 7> &neighbors) noexcept {
  if (!std::isfinite(centre) || centre < 1 || centre > 16)
    return std::numeric_limits<double>::quiet_NaN();
  double sum = 2 * centre;
  unsigned count = 2;
  for (double c : neighbors) {
    if (!std::isfinite(c) || c < 1 || c > 16)
      return std::numeric_limits<double>::quiet_NaN();
    if (c > 1.5 && c < 12) { sum += c; ++count; }
  }
  return sum / count;
}

} // namespace hundun::tcr::detail

namespace hundun::detail {

// Per-step species history and three group coefficients.

void DynamicTcrHistory::configure(PlanFingerprint model, std::size_t cells, std::size_t species,
               double initial_cd, std::uint64_t initial_step) {
  step_=initial_step; discard();
  ns_ = species;
  stride_ = 5 * ns_ + 3;
  width_ = static_cast<std::uint32_t>(24 + 8 * stride_);
  identity_ = (model ^ UINT64_C(0x54435244594e0001) ^ ns_) * UINT64_C(1099511628211);
  if (!identity_) identity_ = 1;
  accepted_.assign(cells * stride_, 0.);
  trial_.resize(accepted_.size());
  bytes_.resize(cells * width_);
  trial_bytes_.resize(bytes_.size());
  for (std::size_t i = 0; i < cells; ++i) {
    auto *p = accepted_.data() + i * stride_;
    for (std::size_t s = 0; s < ns_; ++s) p[5*s+2] = p[5*s+3] = 1.;
    std::fill(p + 5*ns_, p + stride_, initial_cd);
  }
  encode(accepted_, step_, bytes_);
}

std::uint64_t DynamicTcrHistory::owned_bytes() const noexcept {
  return sizeof(*this) + 8 * (accepted_.capacity() + trial_.capacity()) +
         bytes_.capacity() + trial_bytes_.capacity();
}

std::size_t DynamicTcrHistory::species() const noexcept { return ns_; }

std::size_t DynamicTcrHistory::stride() const noexcept { return stride_; }

const double *DynamicTcrHistory::accepted(std::size_t cell) const noexcept {
  return accepted_.data() + cell * stride_;
}

double *DynamicTcrHistory::candidate(std::size_t cell) noexcept {
  return trial_.data() + cell * stride_;
}

Status DynamicTcrHistory::begin(std::uint64_t step) noexcept {
  discard();
  if (step != step_ || step == UINT64_MAX) return invalid();
  std::copy(accepted_.begin(), accepted_.end(), trial_.begin());
  preparing_ = true;
  candidate_step_ = step + 1;
  return {};
}

Status DynamicTcrHistory::seal() noexcept {
  if (!preparing_ || !valid(trial_)) return invalid();
  encode(trial_, candidate_step_, trial_bytes_);
  pending_ = true;
  preparing_ = false;
  return {};
}

void DynamicTcrHistory::discard() noexcept { pending_ = preparing_ = false; }

void DynamicTcrHistory::commit() noexcept {
  if (!pending_) return;
  accepted_.swap(trial_);
  bytes_.swap(trial_bytes_);
  step_ = candidate_step_;
  discard();
}

RestartCellRecordsView DynamicTcrHistory::snapshot() const noexcept {
  return {identity_, width_, {bytes_.data(), bytes_.size()}};
}

RestartCellRecordsView DynamicTcrHistory::prepared_snapshot() const noexcept {
  return pending_ ? RestartCellRecordsView{identity_, width_,
                     {trial_bytes_.data(), trial_bytes_.size()}} : RestartCellRecordsView{};
}

Status DynamicTcrHistory::restore(Span<const std::uint8_t> bytes, std::uint64_t step) noexcept {
  discard();
  if (bytes.size != bytes_.size() || (bytes.size && !bytes.data)) return invalid();
  for (std::size_t cell = 0; cell < accepted_.size()/stride_; ++cell) {
    const auto *p = bytes.data + cell * width_;
    if (get(p) != step || get(p+8) != step%4 || get(p+16) != ns_)
      return invalid();
    for (std::size_t i = 0; i < stride_; ++i) {
      const auto bits = get(p+24+8*i);
      std::memcpy(trial_.data()+cell*stride_+i, &bits, 8);
    }
  }
  if (!valid(trial_)) return invalid();
  std::copy(bytes.data, bytes.data+bytes.size, trial_bytes_.begin());
  candidate_step_ = step;
  pending_ = true;
  return {};
}

Status DynamicTcrHistory::invalid() noexcept { return {StatusCode::invalid_plan, 10236}; }

std::uint64_t DynamicTcrHistory::get(const std::uint8_t *p) noexcept {
  std::uint64_t v{}; for (unsigned i=0;i<8;++i) v|=std::uint64_t(p[i])<<(8*i);
  return v;
}

void DynamicTcrHistory::put(std::uint8_t *p, std::uint64_t v) noexcept {
  for (unsigned i=0;i<8;++i) p[i]=std::uint8_t(v>>(8*i));
}

void DynamicTcrHistory::encode(const std::vector<double> &values, std::uint64_t step,
             std::vector<std::uint8_t> &bytes) const noexcept {
  for (std::size_t cell=0;cell<values.size()/stride_;++cell) {
    auto *p=bytes.data()+cell*width_;
    put(p,step); put(p+8,step%4); put(p+16,ns_);
    for (std::size_t i=0;i<stride_;++i) {
      std::uint64_t bits; std::memcpy(&bits,values.data()+cell*stride_+i,8);
      put(p+24+8*i,bits);
    }
  }
}

bool DynamicTcrHistory::valid(const std::vector<double> &values) const noexcept {
  for (double v:values) if (!std::isfinite(v)) return false;
  for (std::size_t cell=0;cell<values.size()/stride_;++cell) {
    const auto *p=values.data()+cell*stride_;
    for (std::size_t s=0;s<ns_;++s)
      if (p[5*s+2]<0 || p[5*s+3]<1e-4 || p[5*s+3]>1 ||
          p[5*s+4]<0 || p[5*s+4]>3 || std::floor(p[5*s+4])!=p[5*s+4]) return false;
    for (unsigned g=0;g<3;++g)
      if (p[5*ns_+g]<1 || p[5*ns_+g]>16) return false;
  }
  return true;
}

// Rate windows, model clocks and per-cell mixing coefficients.

void Dyn711History::configure(PlanFingerprint model, std::size_t cells, std::size_t species,
               double initial_cphi, std::uint64_t initial_step) {
  ns_ = species;
  width_ = static_cast<std::uint32_t>(40 + 40 * ns_);
  identity_ = (model ^ UINT64_C(0x5443523731310001) ^ ns_) * UINT64_C(1099511628211);
  if (!identity_) identity_ = 1;
  step_ = initial_step; calls_ = 0;
  discard();
  accepted_.assign(cells * ns_, Rate{});
  trial_ = accepted_;
  cphi_.assign(cells, initial_cphi);
  trial_cphi_ = cphi_;
  staged_.resize(cells * ns_);
  cphi_staged_.resize(cells);
  inactive_.resize(cells);
  bytes_.resize(cells * width_);
  trial_bytes_.resize(bytes_.size());
  encode(accepted_, cphi_, step_, 0, bytes_);
}

std::uint64_t Dyn711History::owned_bytes() const noexcept {
  return sizeof(*this) + sizeof(Rate) * (accepted_.capacity() + trial_.capacity()) +
      8 * (cphi_.capacity() + trial_cphi_.capacity()) + staged_.capacity() +
      cphi_staged_.capacity() + inactive_.capacity() + bytes_.capacity() + trial_bytes_.capacity();
}

const Dyn711History::Rate &Dyn711History::accepted(std::size_t cell, std::size_t species) const noexcept {
  return accepted_[cell * ns_ + species];
}

std::size_t Dyn711History::cells() const noexcept { return cphi_.size(); }

std::size_t Dyn711History::species() const noexcept { return ns_; }

double Dyn711History::cphi(std::size_t cell) const noexcept { return cphi_[cell]; }

Dyn711History::Clock Dyn711History::clock() const noexcept { return clock_at(calls_); }

std::uint64_t Dyn711History::statistics_calls() const noexcept { return calls_; }

Status Dyn711History::begin(std::uint64_t step) noexcept {
  discard();
  if (step != step_ || step == UINT64_MAX || calls_ == UINT64_MAX || ns_ == 0)
    return invalid();
  std::copy(accepted_.begin(), accepted_.end(), trial_.begin());
  std::copy(cphi_.begin(), cphi_.end(), trial_cphi_.begin());
  std::fill(staged_.begin(), staged_.end(), 0);
  std::fill(inactive_.begin(), inactive_.end(), 0);
  std::fill(cphi_staged_.begin(), cphi_staged_.end(),
      tcr::detail::dyn711_tick(clock()).update_cphi ? 0 : 1);
  candidate_step_ = step + 1;
  candidate_calls_ = calls_ + 1;
  preparing_ = true;
  return {};
}

Status Dyn711History::stage_rate(std::size_t cell, std::size_t species, double dt,
    double pdf_rate, double psr_rate, double eta, double chemical_time,
    double flow_time, double weak_sum) noexcept {
  if (!preparing_ || cell >= cphi_.size() || species >= ns_ || inactive_[cell])
    return invalid();
  const auto i = cell * ns_ + species;
  if (!tcr::detail::dyn711_advance_rate(accepted_[i], clock(), dt, pdf_rate, psr_rate,
      eta, chemical_time, flow_time, weak_sum, trial_[i])) return invalid();
  staged_[i] = 1;
  return {};
}

Status Dyn711History::stage_cphi(std::size_t cell, double value) noexcept {
  if (!preparing_ || cell >= cphi_.size() || inactive_[cell] ||
      !tcr::detail::dyn711_tick(clock()).update_cphi ||
      !std::isfinite(value) || value < 1 || value > 16) return invalid();
  trial_cphi_[cell] = value;
  cphi_staged_[cell] = 1;
  return {};
}

Status Dyn711History::stage_inactive(std::size_t cell) noexcept {
  if (!preparing_ || cell >= cphi_.size()) return invalid();
  const auto begin = cell * ns_;
  std::copy(accepted_.begin()+begin, accepted_.begin()+begin+ns_, trial_.begin()+begin);
  trial_cphi_[cell] = cphi_[cell];
  std::fill(staged_.begin()+begin, staged_.begin()+begin+ns_, 1);
  cphi_staged_[cell] = inactive_[cell] = 1;
  return {};
}

Status Dyn711History::seal() noexcept {
  if (!preparing_ || std::find(staged_.begin(), staged_.end(), 0) != staged_.end() ||
      std::find(cphi_staged_.begin(), cphi_staged_.end(), 0) != cphi_staged_.end() ||
      !valid(trial_, trial_cphi_)) return invalid();
  encode(trial_, trial_cphi_, candidate_step_, candidate_calls_, trial_bytes_);
  preparing_ = false;
  pending_ = true;
  return {};
}

void Dyn711History::discard() noexcept { preparing_ = pending_ = false; }

void Dyn711History::commit() noexcept {
  if (!pending_) return;
  accepted_.swap(trial_); cphi_.swap(trial_cphi_); bytes_.swap(trial_bytes_);
  step_ = candidate_step_; calls_ = candidate_calls_;
  discard();
}

RestartCellRecordsView Dyn711History::snapshot() const noexcept {
  return {identity_, width_, {bytes_.data(), bytes_.size()}};
}

RestartCellRecordsView Dyn711History::prepared_snapshot() const noexcept {
  return pending_ ? RestartCellRecordsView{identity_, width_,
      {trial_bytes_.data(), trial_bytes_.size()}} : RestartCellRecordsView{};
}

Status Dyn711History::restore(Span<const std::uint8_t> data, std::uint64_t step) noexcept {
  discard();
  if (data.size != bytes_.size() || !data.data || cphi_.empty()) return invalid();
  const auto calls = get(data.data + 8);
  if (calls > step) return invalid();
  const auto packed = pack(clock_at(calls));
  for (std::size_t cell=0; cell<cphi_.size(); ++cell) {
    const auto *p = data.data + cell * width_;
    if (get(p) != step || get(p+8) != calls || get(p+16) != ns_ || get(p+24) != packed)
      return invalid();
    trial_cphi_[cell] = real(p+32);
    for (std::size_t q=0; q<ns_; ++q) {
      const auto *r = p+40+40*q;
      const auto flags = get(r+32);
      if (flags > 2) return invalid(); // Upper and linear endpoint are exclusive.
      trial_[cell*ns_+q] = {real(r), real(r+8), real(r+16), real(r+24),
                           flags == 1, flags == 2};
    }
  }
  if (!valid(trial_, trial_cphi_)) return invalid();
  std::copy(data.data, data.data+data.size, trial_bytes_.begin());
  candidate_step_ = step; candidate_calls_ = calls; pending_ = true;
  return {};
}

Status Dyn711History::invalid() noexcept { return {StatusCode::invalid_plan, 10241}; }

Dyn711History::Clock Dyn711History::clock_at(std::uint64_t calls) noexcept {
  return {static_cast<unsigned>(calls % 9),
      calls == 0 ? 0u : calls == 1 ? 6u : 12u-static_cast<unsigned>((calls-2)%7),
      calls >= 9};
}

std::uint64_t Dyn711History::pack(Clock c) noexcept {
  return c.rate_intervals | (std::uint64_t(c.cphi_count)<<8) |
      (std::uint64_t(c.rates_initialized)<<16);
}

std::uint64_t Dyn711History::get(const std::uint8_t *p) noexcept {
  std::uint64_t value{};
  for (unsigned i=0;i<8;++i) value |= std::uint64_t(p[i])<<(8*i);
  return value;
}

void Dyn711History::put(std::uint8_t *p, std::uint64_t value) noexcept {
  for (unsigned i=0;i<8;++i) p[i]=std::uint8_t(value>>(8*i));
}

double Dyn711History::real(const std::uint8_t *p) noexcept {
  const auto bits=get(p); double value; std::memcpy(&value,&bits,8); return value;
}

void Dyn711History::put_real(std::uint8_t *p, double value) noexcept {
  std::uint64_t bits; std::memcpy(&bits,&value,8); put(p,bits);
}

void Dyn711History::encode(const std::vector<Rate> &values, const std::vector<double> &cphi,
    std::uint64_t step, std::uint64_t calls, std::vector<std::uint8_t> &bytes) const noexcept {
  for (std::size_t cell=0;cell<cphi.size();++cell) {
    auto *p=bytes.data()+cell*width_;
    put(p,step); put(p+8,calls); put(p+16,ns_); put(p+24,pack(clock_at(calls)));
    put_real(p+32,cphi[cell]);
    for (std::size_t q=0;q<ns_;++q) {
      auto *r=p+40+40*q; const auto &v=values[cell*ns_+q];
      put_real(r,v.pdf_sum); put_real(r+8,v.psr_sum);
      put_real(r+16,v.selected); put_real(r+24,v.effective);
      put(r+32,v.upper_branch ? 1 : v.linear_endpoint ? 2 : 0);
    }
  }
}

bool Dyn711History::valid(const std::vector<Rate> &values, const std::vector<double> &cphi) noexcept {
  for (const auto &v:values)
    if (!std::isfinite(v.pdf_sum) || !std::isfinite(v.psr_sum) ||
        !std::isfinite(v.selected) || v.selected < 0 ||
        !std::isfinite(v.effective) || v.effective != std::min(1.,v.selected) ||
        (v.upper_branch && v.linear_endpoint)) return false;
  for (double c:cphi) if (!std::isfinite(c) || c<1 || c>16) return false;
  return true;
}

// Selection, commit and restart of the active TCR history.

void ProductTcrHistory::configure_dyn711(PlanFingerprint model, std::size_t cells,
                       std::size_t species, double initial_cphi) {
  dynamic_.reset();
  dyn711_ = std::make_unique<Dyn711History>();
  dyn711_->configure(model, cells, species, initial_cphi);
  identity_ = dyn711_->snapshot().identity;
}

Dyn711History *ProductTcrHistory::dyn711() noexcept { return dyn711_.get(); }

const Dyn711History *ProductTcrHistory::dyn711() const noexcept { return dyn711_.get(); }

void ProductTcrHistory::configure_dynamic(PlanFingerprint model, std::size_t cells,
                        std::size_t species, double initial_cd) {
  dyn711_.reset();
  dynamic_ = std::make_unique<DynamicTcrHistory>();
  dynamic_->configure(model, cells, species, initial_cd);
  identity_ = dynamic_->snapshot().identity;
}

DynamicTcrHistory *ProductTcrHistory::dynamic() noexcept { return dynamic_.get(); }

const DynamicTcrHistory *ProductTcrHistory::dynamic() const noexcept { return dynamic_.get(); }

void ProductTcrHistory::configure(PlanFingerprint model, std::size_t cells,
               int initialization_sign) {
  dynamic_.reset(); dyn711_.reset();
  initialization_sign_ = initialization_sign;
  identity_ =
      (model ^ UINT64_C(0x5443524849530001)) * UINT64_C(1099511628211);
  if (identity_ == 0)
    identity_ = 1;
  accepted_.resize(cells);
  trial_.resize(cells);
  accepted_bytes_.resize(cells * record_bytes);
  trial_bytes_.resize(cells * record_bytes);
  for (std::size_t i = 0; i < cells; ++i) {
    accepted_[i].revision = {0, 1, 1};
    encode(accepted_[i], accepted_bytes_.data() + i * record_bytes);
  }
}

std::uint64_t ProductTcrHistory::owned_bytes() const noexcept {
  if (dyn711_) return sizeof(*this) + dyn711_->owned_bytes();
  if (dynamic_) return sizeof(*this) + dynamic_->owned_bytes();
  return sizeof(*this) +
         (accepted_.capacity() + trial_.capacity()) *
             sizeof(tcr::detail::History) +
         accepted_bytes_.capacity() + trial_bytes_.capacity();
}

bool ProductTcrHistory::enabled() const noexcept { return identity_ != 0; }

RestartCellRecordsView ProductTcrHistory::snapshot() const noexcept {
  if (dyn711_) return dyn711_->snapshot();
  if (dynamic_) return dynamic_->snapshot();
  return enabled() ? RestartCellRecordsView{identity_,
                                            record_bytes,
                                            {accepted_bytes_.data(),
                                             accepted_bytes_.size()}}
                   : RestartCellRecordsView{};
}

RestartCellRecordsView ProductTcrHistory::prepared_snapshot() const noexcept {
  if (dyn711_) return dyn711_->prepared_snapshot();
  if (dynamic_) return dynamic_->prepared_snapshot();
  return pending_ ? RestartCellRecordsView{identity_,
                                           record_bytes,
                                           {trial_bytes_.data(),
                                            trial_bytes_.size()}}
                  : RestartCellRecordsView{};
}

const tcr::detail::History &ProductTcrHistory::accepted(std::size_t cell) const noexcept {
  return accepted_[cell];
}

bool ProductTcrHistory::stage(std::size_t cell, const tcr::detail::Trial &trial,
           std::uint64_t step) noexcept {
  const auto &accepted_state = accepted_[cell];
  if (accepted_state.revision.accepted_step != step ||
      accepted_state.revision.input_revision == UINT64_MAX)
    return false;
  const auto candidate = tcr::detail::accept(
      accepted_state, trial, {step + 1, accepted_state.revision.input_revision + 1, 1});
  if (!candidate.available)
    return false;
  trial_[cell] = candidate.candidate;
  encode(trial_[cell], trial_bytes_.data() + cell * record_bytes);
  return true;
}

bool ProductTcrHistory::stage_inactive(std::size_t cell, std::uint64_t step) noexcept {
  tcr::detail::TrialRequest request;
  request.expected_revision = accepted_[cell].revision;
  request.mode = tcr::detail::Mode::off;
  return stage(cell, tcr::detail::prepare(accepted_[cell], request), step);
}

Status ProductTcrHistory::seal() noexcept {
  if (dyn711_) return dyn711_->seal();
  if (dynamic_) return dynamic_->seal();
  pending_ = enabled();
  return {};
}

void ProductTcrHistory::discard() noexcept {
  pending_ = false;
  if (dynamic_) dynamic_->discard();
  if (dyn711_) dyn711_->discard();
}

void ProductTcrHistory::commit() noexcept {
  if (dyn711_) { dyn711_->commit(); return; }
  if (dynamic_) { dynamic_->commit(); return; }
  assert(!enabled() || pending_);
  if (!pending_)
    return;
  accepted_.swap(trial_);
  accepted_bytes_.swap(trial_bytes_);
  pending_ = false;
}

Status ProductTcrHistory::stage_restore(const RestartImage &image) noexcept {
  discard();
  if (!image.cell_record_lengths.empty() ||
      image.cell_record_identity != identity_ ||
      image.cell_record_bytes != snapshot().record_bytes ||
      image.cell_records.size() != snapshot().values.size)
    return invalid();
  const bool model_records=image.source_format_version==4 || image.source_format_version==6;
  if (model_records != enabled())
    return invalid();
  if (!enabled())
    return {};
  if ((image.source_format_version==4 && image.backward_euler_recovery) ||
      (image.source_format_version==6 && !image.backward_euler_recovery))
    return invalid();
  return stage_restore_records(
      {image.cell_records.data(), image.cell_records.size()}, image.step);
}

Status ProductTcrHistory::stage_restore_records(Span<const std::uint8_t> records,
                             std::uint64_t step) noexcept {
  discard();
  if (dyn711_) return dyn711_->restore(records, step);
  if (dynamic_) return dynamic_->restore(records, step);
  if (records.size != accepted_bytes_.size() ||
      (records.size && !records.data))
    return invalid();
  if (!enabled())
    return {};
  for (std::size_t i = 0; i < accepted_.size(); ++i) {
    auto &history = trial_[i];
    if (!decode(records.data + i * record_bytes, history) ||
        history.revision.accepted_step != step ||
        history.revision.input_revision == 0 ||
        !tcr::detail::restore(history, history.revision).available ||
        (history.initialized &&
         (history.mapping_identity !=
              tcr::detail::kReactantMoleFractionMappingIdentity ||
          (initialization_sign_ != 0 &&
           history.initialization_sign != initialization_sign_))))
      return invalid();
  }
  std::copy(records.data, records.data + records.size, trial_bytes_.begin());
  seal();
  return {};
}

Status ProductTcrHistory::invalid() noexcept { return {StatusCode::invalid_plan, 10217}; }

void ProductTcrHistory::put(std::uint8_t *&p, std::uint64_t v, unsigned n) noexcept {
  for (unsigned i = 0; i < n; ++i)
    *p++ = std::uint8_t(v >> (8 * i));
}

std::uint64_t ProductTcrHistory::get(const std::uint8_t *&p, unsigned n) noexcept {
  std::uint64_t value = 0;
  for (unsigned i = 0; i < n; ++i)
    value |= std::uint64_t(*p++) << (8 * i);
  return value;
}

void ProductTcrHistory::real(std::uint8_t *&p, double v) noexcept {
  std::uint64_t bits;
  std::memcpy(&bits, &v, 8);
  put(p, bits, 8);
}

double ProductTcrHistory::real(const std::uint8_t *&p) noexcept {
  const auto bits = get(p, 8);
  double value;
  std::memcpy(&value, &bits, 8);
  return value;
}

void ProductTcrHistory::revision(std::uint8_t *&p, portable::Revision v) noexcept {
  put(p, v.accepted_step, 8);
  put(p, v.input_revision, 8);
  put(p, v.algorithm_version, 4);
}

portable::Revision ProductTcrHistory::revision(const std::uint8_t *&p) noexcept {
  const auto step = get(p, 8), input = get(p, 8);
  const auto algorithm = get(p, 4);
  return {step, input, std::uint32_t(algorithm)};
}

void ProductTcrHistory::encode(const tcr::detail::History &h, std::uint8_t *p) noexcept {
  revision(p, h.revision);
  put(p, h.initialized, 4);
  real(p, h.input.eta);
  real(p, h.input.rate_ratio);
  real(p, h.signed_root);
  real(p, h.control);
  put(p, h.branch_sign + 1, 4);
  put(p, h.initialization_sign + 1, 4);
  put(p, h.mapping_identity, 8);
  put(p, h.fold_count, 8);
  real(p, h.last_fold.eta);
  real(p, h.last_fold.rate_ratio);
  revision(p, h.last_fold_base_revision);
  put(p, 0, 4);
}

bool ProductTcrHistory::decode(const std::uint8_t *p, tcr::detail::History &h) noexcept {
  h = {};
  h.revision = revision(p);
  const auto initialized = get(p, 4);
  h.initialized = initialized != 0;
  h.input = {real(p), real(p)};
  h.signed_root = real(p);
  h.control = real(p);
  const auto branch = get(p, 4), initial = get(p, 4);
  if (initialized > 1 || branch > 2 || initial > 2)
    return false;
  h.branch_sign = int(branch) - 1;
  h.initialization_sign = int(initial) - 1;
  h.mapping_identity = get(p, 8);
  h.fold_count = get(p, 8);
  h.last_fold = {real(p), real(p)};
  h.last_fold_base_revision = revision(p);
  if (get(p, 4) != 0)
    return false;
  // A nonexistent fold has one canonical encoding, including its revision.
  if (h.fold_count == 0 &&
      (h.last_fold.eta != 0 || h.last_fold.rate_ratio != 0 ||
       h.last_fold_base_revision != portable::Revision{}))
    return false;
  return true;
}

// Partition exchange, statistics and spatial filtering.

std::uint64_t DynamicTcrPlan::owned_bytes() const noexcept { return owned_bytes_; }

RemoteDonorExchangeStats DynamicTcrPlan::stats() const noexcept { return halo_.stats(); }

template<class F>
void DynamicTcrPlan::filter(Int3 c, F consume, bool backward) const noexcept {
  // A global low face uses a forward pair. Partition faces use the same
  // backward test filter as interior cells.
  int offset[3]{-1,-1,-1};
  const int local[]{c.x,c.y,c.z}, begin[]{patch_.begin.x,patch_.begin.y,patch_.begin.z};
  for(unsigned d=0;d<3;++d)
    if(!backward && !periodic_[d] && local[d]+begin[d]==0) offset[d]=1;
  for(int k=0;k<2;++k)for(int j=0;j<2;++j)for(int i=0;i<2;++i) {
    const Int3 p{c.x+i*offset[0],c.y+j*offset[1],c.z+k*offset[2]};
    Int3 g{};
    if(canonical(p,g) && view_.unchecked(p,0)>0) consume(p);
  }
}

Status DynamicTcrPlan::invalid() noexcept { return {StatusCode::invalid_plan,10237}; }

Status DynamicTcrPlan::agree(Status local) const noexcept {
  int failed=local ? INT_MAX : rank_, first{};
  if(MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  if(first==INT_MAX)return {};
  unsigned words[]{unsigned(local.code),local.detail};
  if(MPI_Bcast(words,2,MPI_UNSIGNED,first,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  return {static_cast<StatusCode>(words[0]),words[1]};
}
bool DynamicTcrPlan::canonical(Int3 local,Int3 &global) const noexcept {
  const auto n=geometry_->global_cells();
  int p[]{local.x+patch_.begin.x,local.y+patch_.begin.y,local.z+patch_.begin.z};
  const int size[]{n.x,n.y,n.z};
  for(unsigned d=0;d<3;++d) {
    if(periodic_[d])p[d]=(p[d]%size[d]+size[d])%size[d];
    else if(p[d]<0 || p[d]>=size[d])return false;
  }
  global={p[0],p[1],p[2]};return true;
}
Int3 DynamicTcrPlan::neighbor(Int3 p,unsigned d,int direction) const noexcept {
  if(d==0)p.x+=direction;else if(d==1)p.y+=direction;else p.z+=direction;
  return p;
}
double DynamicTcrPlan::coordinate(Int3 p,unsigned d) const noexcept {
  const int g[]{p.x+patch_.begin.x,p.y+patch_.begin.y,p.z+patch_.begin.z};
  const auto &axis=geometry_->axis(static_cast<CartesianAxis>(d));
  const auto centres=axis.centres(),faces=axis.faces();
  const auto n=int(centres.size);
  const int index=(g[d]%n+n)%n;
  const int cycle=(g[d]-index)/n;
  return centres.data[index]+cycle*(faces.data[faces.size-1]-faces.data[0]);
}
Status DynamicTcrPlan::exchange() noexcept {
  auto s=agree(halo_.preflight_exchange(10,{&view_,1}));
  if(s)s=halo_.exchange(10,{&view_,1});
  return s;
}
Status DynamicTcrPlan::configure(MPI_Comm comm,const CartesianGeometryPlan &geometry,
    MeshPatch patch,std::array<bool,3> periodic,std::size_t species,
    std::array<std::size_t,3> groups,std::uint64_t maximum_bytes) {
  if(comm==MPI_COMM_NULL)return invalid();
  comm_=comm;
  if(MPI_Comm_rank(comm,&rank_)!=MPI_SUCCESS)return {StatusCode::mpi_failure,10237};
  geometry_=&geometry;patch_=patch;periodic_=periodic;ns_=species;groups_=groups;
  auto s=agree(ns_<2 || ns_>120 || !geometry.fingerprint() ? invalid() : Status{});
  if(!s)return s;
  const std::uint64_t sy=std::uint64_t(patch.cells.x)+4,
      sz=sy*(std::uint64_t(patch.cells.y)+4),stride=sz*(std::uint64_t(patch.cells.z)+4);
  const auto components=std::max<std::size_t>(20,1+2*ns_);
  s=agree(stride>SIZE_MAX/(8*components) || stride>maximum_bytes/(8*components)
      ? Status{StatusCode::allocation_failure,10237} : Status{});
  if(!s)return s;
  std::vector<GlobalCellId> ids;std::vector<Int3> targets;
  try {
    storage_.assign(stride*components,0.);
    for(int z=-2;z<patch.cells.z+2;++z)for(int y=-2;y<patch.cells.y+2;++y)
      for(int x=-2;x<patch.cells.x+2;++x) {
        if(x>=0 && x<patch.cells.x && y>=0 && y<patch.cells.y && z>=0 && z<patch.cells.z)continue;
        const Int3 p{x,y,z};Int3 g{};
        if(!canonical(p,g))continue;
        const auto n=geometry.global_cells();
        ids.push_back(std::uint64_t(g.x)+std::uint64_t(n.x)*(std::uint64_t(g.y)+std::uint64_t(n.y)*g.z));
        targets.push_back(p);
      }
  } catch(...) { s={StatusCode::allocation_failure,10237}; }
  s=agree(s);if(!s)return s;
  view_.base=storage_.data()+2+2*sy+2*sz;view_.interior=patch.cells;view_.ghosts={2,2,2};
  view_.components=static_cast<std::uint8_t>(components);view_.stride_y=sy;view_.stride_z=sz;
  view_.component_stride=stride;view_.field=1;view_.revision=1;
  view_.storage_identity=reinterpret_cast<StorageIdentity>(storage_.data());
  view_.revision_domain=geometry.fingerprint();
  const RemoteDonorTargets target{geometry.fingerprint(),2,periodic,{ids.data(),ids.size()},{targets.data(),targets.size()}};
  const RemoteDonorFieldSpec field{1,static_cast<std::uint8_t>(components)};
  s=RemoteDonorExchangePlan::analyze_cells(comm,geometry.global_cells(),patch,target,{&field,1},10,halo_);
  if(!s)return s;
  const auto stats=halo_.stats();
  owned_bytes_=sizeof(*this)+8*storage_.capacity()+256*(stats.received_cells+stats.supplied_cells)+2*stats.bytes_per_exchange;
  s=agree(owned_bytes_>maximum_bytes ? Status{StatusCode::allocation_failure,10237} : Status{});
  if(s)s=halo_.bind(comm);
  count_=std::size_t(patch.cells.x)*patch.cells.y*patch.cells.z;
  return s;
}
Status DynamicTcrPlan::stage_rates(Dyn711History &history,
    const TurbulencePlan &turbulence, const Dyn711StatisticsInput &input) noexcept {
  if(comm_==MPI_COMM_NULL)return invalid();
  const auto cells=patch_.cells;
  auto status=agree(history.cells()!=count_ || history.species()!=ns_ ||
      !std::isfinite(input.dt) || input.dt<=0 ||
      !std::isfinite(input.weak_rate) || input.weak_rate<=0 ||
      input.molecular_weights.size!=ns_ || !input.molecular_weights.data ||
      !valid_cell_view(input.physical_mass_fractions,cells,0,ns_,0) ||
      !valid_cell_view(input.pdf_rates,cells,0,ns_,0) ||
      !valid_cell_view(input.psr_rates,cells,0,ns_,0) ||
      !valid_cell_view(input.eta,cells,0,1,0) ||
      !valid_cell_view(input.density,cells,0,1,0) ||
      !valid_cell_view(input.molecular_viscosity,cells,0,1,0) ||
      !valid_cell_view(input.velocity_gradient,cells,0,9,0) ||
      (input.activity.size && (input.activity.size!=count_ || !input.activity.data))
      ? invalid() : Status{});
  if(!status)return status;
  // Before any conditional model work, ensure each rank advances the same
  // accepted model clock and interval. Fixed-size reductions precede ns data.
  std::uint64_t lower[2]{history.statistics_calls(),ns_},upper[2]{lower[0],lower[1]};
  if(MPI_Allreduce(MPI_IN_PLACE,lower,2,MPI_UINT64_T,MPI_MIN,comm_)!=MPI_SUCCESS ||
      MPI_Allreduce(MPI_IN_PLACE,upper,2,MPI_UINT64_T,MPI_MAX,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  double controls[4]{input.dt,input.weak_rate,-input.dt,-input.weak_rate};
  if(MPI_Allreduce(MPI_IN_PLACE,controls,4,MPI_DOUBLE,MPI_MAX,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  if(lower[0]!=upper[0] || lower[1]!=upper[1] ||
      controls[0]!=-controls[2] || controls[1]!=-controls[3])
    return invalid();
  for(std::size_t q=0;q<ns_;++q)
    if(!std::isfinite(input.molecular_weights.data[q]) || input.molecular_weights.data[q]<=0)
      status=invalid();
  status=agree(status);if(!status)return status;
  const auto active=[&](std::size_t i){return !input.activity.size || input.activity.data[i]!=0;};
  // Floors and the one-second fallback cap are the original chemical-clock
  // policy. The physical local SGS clock has its independently approved units.
  std::array<double,240> maxima;
  maxima.fill(1e-12);
  const auto finite_time=[](long double value) {
    return static_cast<double>(std::min(value,
        static_cast<long double>(std::numeric_limits<double>::max())));
  };
  std::size_t i{};
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    if(input.activity.size && input.activity.data[i]>1)status=invalid();
    if(!active(i))continue;
    const Int3 cell{x,y,z};
    const double eta=input.eta.unchecked(cell,0);
    if(!std::isfinite(eta) || eta<0 || eta>1)status=invalid();
    VelocityGradient gradient;
    for(unsigned q=0;q<9;++q)gradient.value[q]=input.velocity_gradient.unchecked(cell,q);
    SgsState sgs;
    const double rho=input.density.unchecked(cell,0),mu=input.molecular_viscosity.unchecked(cell,0);
    const auto evaluated=turbulence.evaluate_sgs_cell(cell,gradient,rho,mu,sgs);
    if(!evaluated) {status=evaluated;continue;}
    const auto times=tcr::detail::dyn711_resolved_flow_times(sgs.kinetic_energy_m2_s2,
        sgs.dissipation_w_m3,rho,mu,sgs.kinematic_viscosity_m2_s);
    if(!times.available) {status=invalid();continue;}
    view_.unchecked(cell,0)=times.flow;
    double sum{};
    for(std::size_t q=0;q<ns_;++q) {
      const double yq=input.physical_mass_fractions.unchecked(cell,q);
      const double rate=input.psr_rates.unchecked(cell,q),pdf=input.pdf_rates.unchecked(cell,q);
      if(!std::isfinite(yq) || yq<0 || yq>1 || !std::isfinite(rate) || !std::isfinite(pdf)) {
        status=invalid();continue;
      }
      sum+=yq;
      const double n=yq/input.molecular_weights.data[q];
      if(!std::isfinite(n)) {status=invalid();continue;}
      maxima[ns_+q]=std::max(maxima[ns_+q],n);
      if(std::abs(rate)>=input.weak_rate && n>=input.weak_rate)
        maxima[q]=std::max(maxima[q],finite_time(static_cast<long double>(n)/std::abs(rate)));
    }
    if(std::abs(sum-1)>2e-12)status=invalid();
  }
  status=agree(status);if(!status)return status;
  if(MPI_Allreduce(MPI_IN_PLACE,maxima.data(),static_cast<int>(2*ns_),MPI_DOUBLE,MPI_MAX,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  i=0;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    if(!active(i)) {
      const auto staged=history.stage_inactive(i);if(!staged)status=staged;
      continue;
    }
    const Int3 cell{x,y,z};
    for(std::size_t q=0;q<ns_;++q) {
      const double rate=input.psr_rates.unchecked(cell,q);
      const double n=input.physical_mass_fractions.unchecked(cell,q)/input.molecular_weights.data[q];
      const double chemical=std::abs(rate)<input.weak_rate || n<input.weak_rate
          ? std::min(1.,maxima[q]) : finite_time(rate>0
              ? .5L*maxima[ns_+q]/rate : static_cast<long double>(n)/std::abs(rate));
      const auto staged=history.stage_rate(i,q,input.dt,input.pdf_rates.unchecked(cell,q),rate,
          input.eta.unchecked(cell,0),chemical,view_.unchecked(cell,0),input.weak_rate);
      if(!staged)status=staged;
    }
  }
  return agree(status);
}
Status DynamicTcrPlan::finish(DynamicTcrHistory &history,Span<const FieldView> fields,
    ConstFieldView auxiliary,ConstFieldView density,Span<const std::uint8_t> activity,
    std::uint64_t step) noexcept {
  const auto cells=patch_.cells;
  auto s=agree(history.species()!=ns_ || !fields.size || !fields.data ||
      !valid_cell_view(auxiliary,cells,0,ns_+1,0) || !valid_cell_view(density,cells,0,1,0) ||
      (activity.size && (activity.size!=count_ || !activity.data)) ? invalid() : Status{});
  if(!s)return s;
  for(std::size_t f=0;f<fields.size;++f)
    if(!valid_cell_view(as_const(fields.data[f]),cells,0,ns_+1,0))s=invalid();
  s=agree(s);if(!s)return s;
  const auto active=[&](std::size_t i){return !activity.size || activity.data[i]!=0;};
  // Complete weak species rates from the same species' eligible neighbors,
  // with the declared all-species global mean as the REFERENCE fallback.
  double totals[2]{};std::size_t i{};
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    const Int3 c{x,y,z};const auto *p=history.candidate(i);
    view_.unchecked(c,0)=active(i) ? 1 : 0;
    for(std::size_t q=0;q<ns_;++q) {
      view_.unchecked(c,1+2*q)=p[5*q+3];view_.unchecked(c,2+2*q)=p[5*q+4];
      if(active(i) && (p[5*q+4]==1 || p[5*q+4]==2)) {totals[0]+=p[5*q+3];totals[1]+=1;}
    }
  }
  if(MPI_Allreduce(MPI_IN_PLACE,totals,2,MPI_DOUBLE,MPI_SUM,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  s=exchange();if(!s)return s;
  i=0;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    if(!active(i))continue;
    auto *p=history.candidate(i);
    for(std::size_t q=0;q<ns_;++q) {
      if(p[5*q+4]!=3)continue;
      double sum{},count{};
      for(int dz=-1;dz<=1;++dz)for(int dy=-1;dy<=1;++dy)for(int dx=-1;dx<=1;++dx) {
        const Int3 c{x+dx,y+dy,z+dz};Int3 g{};
        if(!canonical(c,g) || view_.unchecked(c,0)==0)continue;
        const auto state=view_.unchecked(c,2+2*q);
        if(state==1 || state==2){sum+=view_.unchecked(c,1+2*q);count+=1;}
      }
      const double value=count ? sum/count : totals[1] ? totals[0]/totals[1] : 1.;
      p[5*q+2]=p[5*q+3]=std::clamp(value,1e-4,1.);
    }
  }
  if(step%4!=0)return history.seal();
  // rho, V, physical means (3), field0 coordinates (3), gradients (9),
  // and two products per group share one prepared statistics arena.
  i=0;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    const Int3 c{x,y,z};const double rho=density.unchecked(c,0);
    if(active(i) && (!std::isfinite(rho) || rho<=0))s=invalid();
    view_.unchecked(c,0)=active(i) ? rho : 0.;
    view_.unchecked(c,1)=geometry_->x().widths().data[x+patch_.begin.x]*
        geometry_->y().widths().data[y+patch_.begin.y]*geometry_->z().widths().data[z+patch_.begin.z];
    for(unsigned group=0;group<3;++group) {
      double mean{};
      if(groups_[group]<ns_)for(std::size_t f=0;f<fields.size;++f)
        mean+=fields.data[f].unchecked(c,groups_[group])/fields.size;
      view_.unchecked(c,2+group)=mean;
      view_.unchecked(c,5+group)=groups_[group]<ns_ ? auxiliary.unchecked(c,groups_[group]) : 0.;
    }
  }
  s=agree(s);if(s)s=exchange();if(!s)return s;
  s=spatial_products(false);if(!s)return s;
  i=0;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    if(!active(i))continue;
    auto *p=history.candidate(i);
    for(unsigned group=0;group<3;++group) {
      if(groups_[group]>=ns_)continue;
      double m2{},lm{};
      filter({x,y,z},[&](Int3 q){m2+=view_.unchecked(q,17+group);lm+=view_.unchecked(q,5+group);});
      p[5*ns_+group]=tcr::detail::dynamic_cd_from_products(m2,lm);
    }
  }
  return history.seal();
}

Status DynamicTcrPlan::spatial_products(bool dyn711) noexcept {
  const auto cells=patch_.cells;
  Status s;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x) {
    const Int3 c{x,y,z};
    for(unsigned group=0;group<3;++group)for(unsigned d=0;d<3;++d) {
      auto a=neighbor(c,d,-1),b=neighbor(c,d,1);Int3 g{};
      if(!canonical(a,g) || view_.unchecked(a,0)==0)a=c;
      if(!canonical(b,g) || view_.unchecked(b,0)==0)b=c;
      const double distance=coordinate(b,d)-coordinate(a,d);
      view_.unchecked(c,8+3*group+d)=distance>0 ?
          (view_.unchecked(b,5+group)-view_.unchecked(a,5+group))/distance : 0.;
    }
  }
  s=exchange();if(!s)return s;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x) {
    const Int3 c{x,y,z};
    for(unsigned group=0;group<3;++group) {
      std::array<tcr::detail::DynamicFilterDonor,8> donors;
      unsigned count{};
      filter(c,[&](Int3 p) {
        auto &donor=donors[count++];
        donor.density=view_.unchecked(p,0);
        donor.volume=view_.unchecked(p,1);
        donor.scalar=view_.unchecked(p,2+group);
        for(unsigned d=0;d<3;++d)donor.gradient[d]=view_.unchecked(p,8+3*group+d);
      },dyn711);
      tcr::detail::DynamicFilterProducts products;
      if(count) {
        tcr::detail::DynamicFilterMoments moments;
        if(!tcr::detail::dynamic_filter_moments(donors.data(),count,moments))s=invalid();
        else {
          products=dyn711 ? tcr::detail::dyn711_filter_products(moments) : tcr::detail::dynamic_filter_products(moments);
          if(!products.available)s=invalid();
        }
      }
      // Use the vacated field0/physical coordinate slots after all gradient
      // reads. Separate products storage avoids aliasing neighboring filters.
      view_.unchecked(c,17+group)=products.available ? products.m_squared : 0.;
      view_.unchecked(c,5+group)=products.available ? products.l_times_m : 0.;
    }
  }
  s=agree(s);if(s)s=exchange();if(!s)return s;
  return s;
}

Status DynamicTcrPlan::finish(Dyn711History &history,
    const std::array<ConstFieldView,3> &means,
    const std::array<ConstFieldView,3> &gradient_coordinates,
    ConstFieldView density,Span<const std::uint8_t> activity) noexcept {
  const auto cells=patch_.cells;
  auto s=agree(history.species()!=ns_ || history.cells()!=count_ ||
      !valid_cell_view(density,cells,0,1,0) ||
      (activity.size && (activity.size!=count_ || !activity.data)) ? invalid() : Status{});
  if(!s)return s;
  for(unsigned g=0;g<3;++g)
    if(!valid_cell_view(means[g],cells,0,1,0) ||
        !valid_cell_view(gradient_coordinates[g],cells,0,1,0))s=invalid();
  s=agree(s);if(!s)return s;
  // The model clock controls collective filter exchanges. Check it across
  // partitions before taking that branch, including imported/rebuilt history.
  const std::uint64_t calls=history.statistics_calls();
  std::uint64_t minimum{},maximum{};
  if(MPI_Allreduce(&calls,&minimum,1,MPI_UINT64_T,MPI_MIN,comm_)!=MPI_SUCCESS ||
      MPI_Allreduce(&calls,&maximum,1,MPI_UINT64_T,MPI_MAX,comm_)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10237};
  if(minimum!=maximum)return invalid();
  if(!tcr::detail::dyn711_tick(history.clock()).update_cphi)return agree(history.seal());
  const auto active=[&](std::size_t i){return !activity.size || activity.data[i]!=0;};
  std::size_t i{};
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    const Int3 c{x,y,z};const double rho=density.unchecked(c,0);
    if(active(i) && (!std::isfinite(rho) || rho<=0))s=invalid();
    view_.unchecked(c,0)=active(i) ? rho : 0.;
    view_.unchecked(c,1)=geometry_->x().widths().data[x+patch_.begin.x]*
        geometry_->y().widths().data[y+patch_.begin.y]*geometry_->z().widths().data[z+patch_.begin.z];
    for(unsigned g=0;g<3;++g) {
      view_.unchecked(c,2+g)=means[g].unchecked(c,0);
      view_.unchecked(c,5+g)=gradient_coordinates[g].unchecked(c,0);
    }
  }
  s=agree(s);if(s)s=exchange();if(!s)return s;
  s=spatial_products(true);if(!s)return s;
  i=0;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    if(!active(i))continue;
    const Int3 c{x,y,z};std::array<double,3> ratios;
    for(unsigned g=0;g<3;++g) {
      double m2{},lm{};
      filter(c,[&](Int3 p){m2+=view_.unchecked(p,17+g);lm+=view_.unchecked(p,5+g);},true);
      ratios[g]=tcr::detail::dyn711_filter_ratio(m2,lm);
    }
    // Coordinates have been consumed; a separate component avoids overwriting
    // products still read by adjacent second filters.
    const double value=tcr::detail::dyn711_select_cphi(ratios);
    if(!std::isfinite(value))s=invalid();
    view_.unchecked(c,2)=value;
  }
  s=agree(s);if(s)s=exchange();if(!s)return s;
  i=0;
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    if(!active(i))continue;
    const Int3 c{x,y,z};std::array<double,7> neighbors;
    // Missing boundary/solid donors have zero smoothing weight. A value at
    // the endpoint 1 is outside the source's strict (1.5,12) inclusion band.
    neighbors.fill(1.);unsigned count{};
    filter(c,[&](Int3 p){if(p.x!=x || p.y!=y || p.z!=z)neighbors[count++]=view_.unchecked(p,2);},true);
    const auto staged=history.stage_cphi(i,tcr::detail::dyn711_smooth_cphi(view_.unchecked(c,2),neighbors));
    if(!staged)s=staged;
  }
  s=agree(s);if(s)s=agree(history.seal());return s;
}

} // namespace hundun::detail

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_detail.hpp"
#include "io_coast_mesh_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "pdf_tcr_detail.hpp"
#include <cstdio>
#include <numeric>

namespace hundun::detail {
namespace {
// The transported state is a signed root. A weak reaction is a distinct
// physical limit, never a pair of roots or a valid history sample.
enum RootCode { dual=10, single=11, denominator=12, invalid=13, safe=20, weak=21 };
struct Root {
  float eta{},ratio{},small{},large{},seed{1};
  int code{safe};
};
struct Donor {
  double s{},square{-1};
  bool known{};
};

double square(double x) { return x*x; }
using Cell=ReactingFields::Cell;
using State=std::array<double,JlSpecies::components>;

// Instantaneous specific progress source [1/s]. Recover the EOS at the
// transported enthalpy for each sample and again at the ensemble mean.
// No integration, active-cell cut or scaling of the subsequent DVODE RHS.
bool progress(const ReactingModel& model,const double* ell,const State& q,
              double pressure,double& source) {
  for (int i=0;i<JlSpecies::count;++i) if (q[i]<0) return false;
  double t,rho;
  if (!model.thermal.invert(q,pressure,rho,t)) return false;
  const auto& mechanism=model.reactor.mechanism;
  const JlRates rates(mechanism,t,rho);
  Cell::Moles rhs;
  rates(q.data(),rhs.data());
  source=0;
  for (int i=0;i<JlSpecies::count;++i) source+=ell[i]*(rhs[i]*mechanism.weight[i]);
  return std::isfinite(source);
}

Root candidates(double eta,double pdf,double mean,double frequency,double threshold,double tol) {
  Root root;
  root.eta=float(eta);
  if (std::max(std::abs(pdf),std::abs(mean))<=tol) {
    root.code=weak;
    return root;
  }
  if (!(eta>=0 && eta<=1)) return root;
  if (std::abs(mean)<=tol) {
    root.code=denominator;
    return root;
  }
  root.code=invalid;
  const double r=pdf/mean;
  if (!(r>=0 && std::isfinite(r) && eta>0)) return root;
  const double d=1-4*eta*(1-eta)*r;
  if (d<0 || (eta==1 && r>1)) return root;
  const double b=1+std::sqrt(d);
  constexpr double eps=8*std::numeric_limits<float>::epsilon();
  double value[2]{};
  int count=0;
  for (double v:{2*eta*r/b,eta==1 ? -1. : b/(2*(1-eta))}) {
    if (v<0 || v>1+eps) continue;
    v=std::min(v,1.);
    const double scale=std::max({v,eta*r,std::numeric_limits<double>::min()});
    if (std::abs((1-eta)*v*v-v+eta*r)>eps*scale) continue;
    if (count && std::abs(v-value[0])<=8*std::numeric_limits<double>::epsilon()) continue;
    value[count++]=v;
  }
  if (!count) return root;
  root.code=count==1 ? single : dual;
  root.ratio=float(r);
  root.small=float(value[0]);
  root.large=float(value[count-1]);
  root.seed=std::abs(mean)/frequency<=threshold ? root.large : root.small;
  return root;
}

// One-cell characteristic stencil, including the fluid and history masks.
// Wire precision is the same on both sides of a partition interface.
struct Stencil {
  std::array<int,3> stride;
  std::array<const float*,3> coord;
  std::array<float*,8> wire;
  bool sample(int p,const double* velocity,double dt,std::array<double,8>& result) const {
    int base=p;
    double t[3];
    for (int j=0;j<3;++j) {
      const double center=coord[j][p],pos=center-dt*velocity[j];
      const int offset=pos<center ? -stride[j] : 0;
      const double l=coord[j][p+offset],r=coord[j][p+offset+stride[j]];
      if (!(r>l)) return false;
      const double f=(pos-l)/(r-l);
      if (!(f>=-1.e-7 && f<=1+1.e-7)) return false;
      t[j]=std::clamp(f,0.,1.);
      base+=offset;
    }
    result.fill(0.);
    for (int k=0;k<2;++k)
      for (int j=0;j<2;++j)
        for (int i=0;i<2;++i) {
          const double w=(i?t[0]:1-t[0])*(j?t[1]:1-t[1])*(k?t[2]:1-t[2]);
          const int q=base+i+j*stride[1]+k*stride[2];
          for (int c=0;c<8;++c) result[c]+=w*wire[c][q];
        }
    return result[7]>.999;
  }
  Donor trace(int p,double dt) const {
    const double vel[]={wire[3][p],wire[4][p],wire[5][p]};
    std::array<double,8> mid,departure;
    if (!sample(p,vel,.5*dt,mid) || !sample(p,mid.data()+3,dt,departure) ||
        departure[2]<=.99) return {};
    const double w=departure[2],s=departure[0]/w;
    return {s,departure[6]/w,std::abs(departure[1])/w>=.8 && std::abs(s)>1.e-7};
  }
};

void trace_roots(CoastBlock& a,std::vector<Donor>& donor) {
  auto* h=a.d("tcr_history");
  auto* branch=a.i("tcr_branch");
  auto* flag=a.i("imbflag");
  auto* velocity=a.f("f");
  auto* wire=a.f("tcr_wire");
  std::fill_n(wire,8*a.n,0.f);
  Stencil stencil{{1,a.sy,a.sz},{a.f("x"),a.f("y"),a.f("z")},{}};
  auto& w=stencil.wire;
  for (int j=0;j<8;++j) w[j]=wire+j*a.n;
  a.each([&](int p,int,int,int) {
    if (flag[p]!=1) return;
    w[7][p]=1;
    for (int j=0;j<3;++j) w[3+j][p]=velocity[j*a.n+p];
    if (!branch[p]) return;
    w[0][p]=float(h[3*p]);
    w[1][p]=float(branch[p]);
    w[2][p]=1;
    w[6][p]=float(square(h[3*p]));
  });
  a.linear().exchange(w.data(),8,2,1);
  a.each([&](int p,int,int,int) {
    if (flag[p]==1) donor[p]=stencil.trace(p,a.dt);
  });
}

// Scheme D minimizes the face-weighted jump penalty plus a unit penalty
// for changing the Da seed. Signed donors and unique roots are fixed.
struct Selection {
  const CoastBlock& a;
  const double* weight;
  const int* flag;
  const int* color;
  const int offset[6]={-1,1,-a.sy,a.sy,-a.sz,a.sz};
  const std::vector<Root>& root;
  std::vector<int> free[2];
  float* pick;
  Selection(CoastBlock& block,const std::vector<Root>& roots)
    : a(block),weight(block.d("tcr_weight")),flag(block.i("imbflag")),color(block.i("tcr_color")),
      root(roots),pick(block.f("tcr_kappa")) {}
  double energy() const {
    double value=0;
    for (const auto& list:free)
      for (int p:list) value+=square(double(pick[p])-root[p].seed);
    a.each([&](int p,int,int,int) {
      if (flag[p]!=1) return;
      for (int i=1;i<6;i+=2)
        value+=weight[6*p+i]*square(double(pick[p])-pick[p+offset[i]]);
    });
    MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_SUM,a.comm);
    return value;
  }
  int relax(int c) {
    int changed=0;
    for (int p:free[c]) {
      const double lo=root[p].small,hi=root[p].large,seed=root[p].seed;
      double w=0,sum=0;
      for (int i=0;i<6;++i) {
        const double wij=weight[6*p+i];
        w+=wij;
        sum+=wij*pick[p+offset[i]];
      }
      const double delta=square(hi-seed)-square(lo-seed)+(hi*hi-lo*lo)*w-2*(hi-lo)*sum;
      if (std::abs(delta)<=1.e-6) continue;
      const float next=float(delta<0 ? hi : lo);
      changed+=next!=pick[p];
      pick[p]=next;
    }
    return changed;
  }
};
} // namespace

void prepare_tcr(CoastBlock& a,const CoastMesh& mesh) {
  auto* weight=a.arrays["tcr_weight"].allocate<double>(6*a.n);
  auto* color=a.arrays["tcr_color"].allocate<int>(a.n);
  a.arrays["tcr_wire"].allocate<float>(8*a.n);
  a.arrays["tcr_frequency"].allocate<double>(a.n);
  for (auto key:{"tcr_kappa","tcr_eta","tcr_status"})
    a.arrays[key].allocate<float>(a.n);
  const double scale=*a.d("tcr_scale");
  const auto* flag=a.i("imbflag");
  const float* coord[]={a.f("x"),a.f("y"),a.f("z")};
  a.each([&](int p,int x,int y,int z) {
    if (flag[p]!=1) return;
    const int g[]={x+mesh.first[0],y+mesh.first[1],z+mesh.first[2]};
    color[p]=(g[0]+g[1]+g[2]+3)%2;
    double width[3];
    for (int d=0;d<3;++d) {
      const auto& axis=mesh.axes[d];
      width[d]=axis[g[d]+1]-axis[g[d]];
      if (std::abs(.5*(axis[g[d]+1]+axis[g[d]])-coord[d][p])>2.e-7)
        throw std::runtime_error("TCR requires aligned Cartesian cell centers");
    }
    for (int i=0;i<6;++i) {
      const int d=i/2,j=g[d]+(i%2 ? 1 : -1);
      if (j<0 || j>=mesh.global[d]) continue;
      const auto& axis=mesh.axes[d];
      const double area=width[(d+1)%3]*width[(d+2)%3];
      const double distance=std::abs(.5*(axis[g[d]+1]+axis[g[d]])-.5*(axis[j+1]+axis[j]));
      weight[6*p+i]=area/distance/scale;
    }
  });
}

bool mix_tcr(CoastBlock& a,const ReactingModel& model,const ReactingFields& fields,float& defect) {
  // Transport touched scalars only. The face weights and departure velocities
  // below therefore still belong to the incoming flow state.
  std::vector<Donor> donor(a.n);
  std::vector<Root> roots(a.n);
  trace_roots(a,donor);
  Selection s(a,roots);
  auto* weights=a.d("tcr_weight");
  const auto* mask=a.f("tcr_wire")+7*a.n;
  const auto* ell=a.d("tcr_map")+21;
  const auto* rho=a.f("rho");
  const auto* volume=a.f("ajc");
  const auto* turbulent=a.f("gam_sgs");
  const auto* visc=a.f("visc");
  const double cd=*a.f("pdf_mix_cd_value"),threshold=*a.d("tcr_da"),tol=*a.d("tcr_weak");
  auto* eta=a.f("tcr_eta");
  auto* status=a.f("tcr_status");
  auto* pick=s.pick;
  std::fill_n(pick,a.n,1.f);
  auto* frequency=a.d("tcr_frequency");
  using Energy=PdfEnthalpy<JlSpecies::count,JlSpecies::fields>;
  const Energy energy(model.thermal);
  auto* tail=a.aligned_gas() ? a.d("acoustic_h") : nullptr;
  const auto* mass=tail ? a.d("acoustic_mass") : nullptr;
  double sums[11]{};
  int count[6]{};
  bool failed=false;
  a.each([&](int p,int,int,int) {
    Cell::Scalar aux;
    Cell::Ensemble samples;
    fields.load(p,aux,samples);
    defect=std::max(defect,Cell::close(samples,model.reactor.mechanism.weight,JlSpecies::n2));
    // Progress rates and mixing must start from the same feasible state.
    if (tail && s.flag[p]==1) {
      Energy::Transfer transfer{};
      if (!energy.project(samples,tail+4*p,transfer)) {
        if (!failed) std::fprintf(stderr,"PDF enthalpy infeasible rank=%d p=%d\n",a.rank,p);
        failed=true;
        return;
      }
      if (transfer.receivers) {
        const double weight=std::abs(double(volume[p]))*mass[p];
        sums[5]+=1.;
        sums[6]+=transfer.receivers;
        sums[7]+=weight*transfer.gained;
        sums[8]+=weight*std::abs(transfer.defect);
        sums[9]+=weight*transfer.variance;
        sums[10]+=weight*transfer.change;
      }
    }
    State mean{};
    for (int f=0;f<4;++f)
      for (int j=0;j<8;++j) {
        fields.scalar[8*(f+1)+j][p]=samples[f][j];
        mean[j]+=.25*samples[f][j];
      }
    if (s.flag[p]!=1) return;
    for (int i=0;i<6;++i) if (!mask[p+s.offset[i]]) weights[6*p+i]=0.;
    const double g=cd*(double(turbulent[p])+visc[p])/.70/
                   (rho[p]*std::pow(std::abs(double(volume[p])),2./3.));
    if (!(g>0 && std::isfinite(g))) { failed=true; return; }
    frequency[p]=g;
    const double total=std::accumulate(mean.begin(),mean.end()-1,0.);
    const double fraction=total>0 ? (mean[JlSpecies::ch4]+mean[JlSpecies::o2])/total : -1.;
    double reference=0,pdf=0;
    const double pressure=model.acoustic ? fields.pressure[p] : model.reference_pressure;
    bool valid=progress(model,ell,mean,pressure,reference);
    for (const auto& sample:samples) {
      State q;
      std::copy(sample.begin(),sample.end(),q.begin());
      double rate=0;
      valid=progress(model,ell,q,pressure,rate) && valid;
      pdf+=.25*rate;
    }
    auto& r=roots[p];
    if (valid) r=candidates(fraction,pdf,reference,g,threshold,tol);
    eta[p]=float(fraction);
    status[p]=float(r.code);
    pick[p]=r.seed;
    if (r.code!=dual) return;
    if (donor[p].known) {
      pick[p]=donor[p].s>=0 ? r.large : r.small;
      ++count[0];
    } else {
      s.free[s.color[p]].push_back(p);
      ++count[1];
    }
  });
  if (a.maximum(float(failed))) return false;
  a.exchange(pick,1);
  const double initial=s.energy();
  int sweeps=0,flips=0;
  for (;;) {
    int changed=0;
    for (int c=0;c<2;++c) {
      changed+=s.relax(c);
      a.exchange(pick,1);
    }
    MPI_Allreduce(MPI_IN_PLACE,&changed,1,MPI_INT,MPI_SUM,a.comm);
    ++sweeps;
    flips+=changed;
    if (!changed) break;
    if (sweeps==256) return false;
  }
  const double final=s.energy();
  if (!(final<=initial+1.e-6*std::max(1.,initial))) return false;

  auto* h=a.d("tcr_history");
  auto* branch=a.i("tcr_branch");
  std::fill_n(h,3*a.n,0.);
  std::fill_n(branch,a.n,0);
  a.each([&](int p,int,int,int) {
    if (s.flag[p]!=1) return;
    const auto& root=roots[p];
    const double k=pick[p],e=eta[p],r=root.ratio;
    if (!(k>=0 && k<=1)) { failed=true; return; }
    const bool change=pick[p]!=root.seed;
    count[2]+=change;
    count[3]+=change && root.code==dual && !donor[p].known;
    if (root.code==single || root.code==dual) {
      if (!(std::abs((1-e)*k*k-k+e*r)<=2.e-5)) { failed=true; return; }
      const double signed_root=2*(1-e)*k-1;
      const double old=donor[p].square,d=square(signed_root);
      if (root.code==dual && old>=0 &&
          (std::abs(d-old)>.5*std::max(old,1.e-12) || std::min(d,old)<1.e-4)) ++count[4];
      h[3*p]=signed_root;
      h[3*p+1]=e;
      h[3*p+2]=r;
      branch[p]=std::signbit(signed_root) ? -1 : 1;
      ++count[5];
    }
    const double g=frequency[p]*std::pow(k,1./3.);
    const double alpha=1/(1+.5*g*a.dt);
    const double vol=std::abs(double(volume[p]));
    sums[0]+=vol;
    sums[1]+=vol*k;
    for (int j=0;j<8;++j) {
      double mean=0,after=0,original=0;
      for (int f=1;f<=4;++f) mean+=.25*fields.scalar[8*f+j][p];
      for (int f=1;f<=4;++f) {
        auto& x=fields.scalar[8*f+j][p];
        const double diff=x-mean;
        original+=square(diff);
        if (alpha!=1.) x=float(mean+alpha*diff);
        after+=.25*x;
      }
      if (j==JlSpecies::ch4) {
        double result=0;
        for (int f=1;f<=4;++f) result+=square(fields.scalar[8*f+j][p]-after);
        const double weight=.25*vol*square(model.reactor.mechanism.weight[j]);
        sums[2]+=weight*original;
        sums[3]+=weight*result;
        sums[4]+=weight*original*square(alpha);
      }
    }
  });
  if (a.maximum(float(failed))) return false;
  MPI_Allreduce(MPI_IN_PLACE,count,6,MPI_INT,MPI_SUM,a.comm);
  MPI_Allreduce(MPI_IN_PLACE,sums,tail ? 11 : 5,MPI_DOUBLE,MPI_SUM,a.comm);
  if (!a.rank && tail && sums[5]>0.)
    std::printf("PDF_ENTHALPY step=%d cells=%.0f fields=%.0f transferred_J=%.12g imbalance_L1_J=%.12g "
                "affected_variance_J2_kg=%.12g delta_variance_J2_kg=%.12g\n",
                *a.i("istep")+1,sums[5],sums[6],sums[7],sums[8],sums[9],sums[10]);
  if (!(sums[0]>0 && std::isfinite(sums[3]))) return false;
  if (!a.rank) {
    char text[640];
    std::snprintf(text,sizeof text,
        "TCR SCHEME D step=%9d known/free/changed/gradient/risk/history= %d %d %d %d %d %d "
        "sweeps=%d flips=%d energy= %.10e %.10e\n"
        "TCR VOLUME MEAN kappa=%.12g var_Y_CH4_before=%.12g after=%.12g predicted=%.12g\n",
        *a.i("istep"),count[0],count[1],count[2],count[3],count[4],count[5],sweeps,flips,initial,final,
        sums[1]/sums[0],sums[2]/sums[0],sums[3]/sums[0],sums[4]/sums[0]);
    std::fputs(text,stdout);
    a.tcr_report=text;
  }
  a.first_tcr_report=false;
  return true;
}

void report_tcr_thermal(CoastBlock& a,float delta_t,float relative_rho) {
  float change[]={delta_t,relative_rho};
  MPI_Allreduce(MPI_IN_PLACE,change,2,MPI_FLOAT,MPI_MAX,a.comm);
  if (!a.rank) {
    char text[180];
    std::snprintf(text,sizeof text,
        " COAST REACTOR THERMO REFRESH step=%9d  max_dT_K= %.9g  max_relative_drho= %.9g\n",
        *a.i("istep"),change[0],change[1]);
    std::fputs(text,stdout);
    a.tcr_report+=text;
  }
}
} // namespace hundun::detail
#endif
