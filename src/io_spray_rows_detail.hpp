// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "io_output_detail.hpp"
#include "spray.hpp"

#include <iomanip>
#include <locale>
#include <sstream>

namespace hundun::detail {

// Both solvers use the same partitioned, accepted-step files. Writing a
// header on every rank also distinguishes an empty partition from a lost one.
class SprayTables final : public spray::Observer {
 public:
  SprayTables(int rank, std::uint64_t step, double time)
      : rank_(rank), step_(step), time_(time) {
    for (auto* stream : {&drops_, &feeds_}) {
      stream->exceptions(std::ios::badbit | std::ios::failbit);
      stream->imbue(std::locale::classic());
      *stream << std::setprecision(17);
    }
    drops_ << "id_high,id_low,age_s,temperature_k,diameter_m,mass_kg,multiplicity,"
              "x_m,y_m,z_m,u_m_s,v_m_s,w_m_s,deformation,rate_s,generation,"
              "level,cell,rank,enthalpy_j_kg\n";
    feeds_ << "step,time_s,injector_id,next_ordinal,parcel_kg,mass_flow_kg_s,"
              "injected_kg,residual_kg\n";
  }

  void parcel(const spray::ParcelSample& s) override {
    const auto& p = s.state;
    drops_ << p.id.high << ',' << p.id.low << ',' << p.age_s << ',' << p.temperature_k
           << ',' << p.droplet_diameter_m << ',' << p.droplet_mass_kg << ',' << p.multiplicity;
    for (double x : p.position_m) drops_ << ',' << x;
    for (double u : p.velocity_m_per_s) drops_ << ',' << u;
    drops_ << ',' << s.deformation << ',' << s.deformation_rate_per_s << ',' << s.generation
           << ',' << s.level << ',' << p.owner_global_cell << ',' << rank_
           << ',' << s.liquid_enthalpy_j_per_kg << '\n';
  }

  void injector(const spray::InjectorSample& s) override {
    feeds_ << step_ << ',' << time_ << ',' << s.id << ',' << s.next_ordinal
           << ',' << s.mass_per_parcel_kg << ',' << s.mass_flow_kg_per_s
           << ',' << double(s.next_ordinal)*s.mass_per_parcel_kg
           << ',' << s.residual_mass_kg << '\n';
  }

  Status write(const std::filesystem::path& dir, IoFailureContext& failure,
               bool write_feeds = true) const {
    const auto suffix = std::to_string(step_) + "_" + std::to_string(rank_) + ".csv";
    if (!output_write_file(dir/("drops"+suffix), drops_.str(), false, &failure) ||
        (write_feeds && !output_write_file(dir/("feeds"+suffix), feeds_.str(), false, &failure)))
      return {StatusCode::io_failure, kOutputFile};
    return {};
  }

 private:
  int rank_;
  std::uint64_t step_;
  double time_;
  std::ostringstream drops_, feeds_;
};

}  // namespace hundun::detail
