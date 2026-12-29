// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace hundun::spray::detail::meter {

struct Knot {
  double diameter_m{};
  double cdf{};
};

// A number CDF, not a mass CDF. A (0,0) sentinel puts the first interval's
// probability at the first positive diameter. The final interval is retained.
class NumberTable {
public:
  explicit NumberTable(std::vector<Knot> knots) : knots_(std::move(knots)) {
    if (knots_.size() < 2 || knots_.front().cdf != 0. ||
        knots_.back().cdf != 1. || !(knots_.front().diameter_m >= 0.))
      throw std::invalid_argument("invalid diameter CDF endpoints");
    for (std::size_t i = 1; i < knots_.size(); ++i) {
      const auto& a = knots_[i-1];
      const auto& b = knots_[i];
      if (!(a.cdf < b.cdf && a.diameter_m < b.diameter_m) ||
          !std::isfinite(b.diameter_m))
        throw std::invalid_argument("unordered diameter CDF");
    }
  }

  std::size_t bytes() const noexcept { return knots_.capacity()*sizeof(Knot); }

  double diameter_m(double u) const noexcept {
    if (!(u >= 0. && u <= 1.) || knots_.empty())
      return std::numeric_limits<double>::quiet_NaN();
    const auto first = knots_.begin() + (knots_.front().diameter_m == 0.);
    if (u <= first->cdf) return first->diameter_m;
    const auto b = std::lower_bound(first + 1, knots_.end(), u,
        [](const Knot& p, double value) { return p.cdf < value; });
    if (u == b->cdf) return b->diameter_m;
    const auto& a = *(b-1);
    const double f = (u-a.cdf)/(b->cdf-a.cdf);
    return a.diameter_m + f*(b->diameter_m-a.diameter_m);
  }

private:
  std::vector<Knot> knots_;
};

enum class SiteLaw { uniform, nearest };
enum class RepeatLaw { independent, last_at_site };

struct Spec {
  std::size_t site_count{};
  double multiplicity{};
  double density_kg_per_m3{};
  SiteLaw sites{SiteLaw::uniform};
  RepeatLaw repeats{RepeatLaw::independent};
};

struct Draw {
  double site{};
  double diameter{};
};

struct Sample {
  std::size_t site{};  // zero-based index into the caller's ordered sites
  double diameter_m{};
  double droplet_mass_kg{};  // mass of one drop, before multiplicity
};

struct Workspace {
  struct Bin {
    std::size_t count{};
    Sample last{};
  };
  explicit Workspace(std::size_t capacity, std::size_t site_count = 0)
      : samples(capacity), bins(site_count) {}
  std::vector<Sample> samples;
  std::vector<Bin> bins;  // only needed for last_at_site
};

enum class Status { ok, invalid, capacity, arithmetic };

struct Report {
  Status status{Status::invalid};
  std::size_t count{};
  double injected_mass_kg{};
  double excess_mass_kg{};  // positive means already supplied
};

// One nozzle, one trial. draw(i) is addressed by relative ordinal, independent
// of rank. Only samples[0,count) on success may be published by the caller.
template<class F>
Report plan(const NumberTable& table, const Spec& spec, double excess_kg,
            double target_kg, F&& draw, Workspace& work) {
  constexpr auto kExactSites = 1ULL << 53;
  if (!spec.site_count || spec.site_count > kExactSites || !(spec.multiplicity > 0.) ||
      !(spec.density_kg_per_m3 > 0.) || !std::isfinite(spec.multiplicity) ||
      !std::isfinite(spec.density_kg_per_m3) || !std::isfinite(excess_kg) ||
      !std::isfinite(target_kg) || target_kg < 0.)
    return {};
  if (excess_kg >= target_kg)
    return {Status::ok, 0, 0., excess_kg-target_kg};

  const bool replace = spec.repeats == RepeatLaw::last_at_site;
  if (replace) {
    if (work.bins.size() < spec.site_count) return {Status::capacity};
    std::fill_n(work.bins.begin(), spec.site_count, Workspace::Bin{});
  }
  const double last = static_cast<double>(spec.site_count-1);
  const double factor = (std::acos(-1.)/6.)*spec.density_kg_per_m3;
  const long double need = static_cast<long double>(target_kg)-excess_kg;
  long double total = 0.;
  std::size_t count = 0;
  while (total < need) {
    if (count == work.samples.size()) return {Status::capacity};
    const Draw u = draw(count);
    if (!(u.site >= 0. && u.site < 1. && u.diameter >= 0. && u.diameter < 1.))
      return {};
    const double index = spec.sites == SiteLaw::uniform
        ? std::floor(u.site*(last+1.)) : std::round(u.site*last);
    const auto site = static_cast<std::size_t>(std::min(index, last));
    const double d = table.diameter_m(u.diameter);
    const double mass = factor*d*d*d;
    const double weight = mass*spec.multiplicity;
    if (!(weight > 0.) || !std::isfinite(weight)) return {Status::arithmetic};
    auto& sample = work.samples[count++];
    sample = {site,d,mass};
    if (replace) {
      auto& bin = work.bins[site];
      // Replace the entire group in O(1), even when the total decreases.
      const long double n = bin.count;
      total -= n*(bin.last.droplet_mass_kg*spec.multiplicity);
      total += (n+1)*weight;
      ++bin.count;
      bin.last = sample;
    } else {
      total += weight;
    }
  }

  if (replace) {
    // Finalise in ordinal order, keeping all draws at a repeated site.
    total = 0.;
    for (std::size_t i = 0; i < count; ++i) {
      auto& sample = work.samples[i];
      sample = work.bins[sample.site].last;
      total += sample.droplet_mass_kg*spec.multiplicity;
    }
  }
  const double injected = static_cast<double>(total);
  const double excess = static_cast<double>(total-need);
  if (!std::isfinite(injected) || !std::isfinite(excess) || excess < 0.)
    return {Status::arithmetic};
  return {Status::ok, count, injected, excess};
}

}  // namespace hundun::spray::detail::meter
