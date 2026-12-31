// SPDX-License-Identifier: Apache-2.0
#include "supersonic_drops_detail.hpp"
#include "supersonic_blocks_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "io_output_detail.hpp"
#include <cmath>

namespace hundun::detail {
namespace {
constexpr Status kSetup{StatusCode::invalid_case, 10401};
constexpr Status kTransfer{StatusCode::invalid_plan, 10402};
constexpr Status kRetry{StatusCode::rejected_step, 10403};

bool wall(const GasPort &port) {
  return port.kind == GasPortKind::no_slip || port.kind == GasPortKind::slip;
}

bool valid_wall(const GasPort &port) {
  const auto v = port.wall_velocity;
  return !wall(port) || (v.x == 0. && v.y == 0. && v.z == 0.);
}
} // namespace

Status GasDrops::configure(const std::filesystem::path &root) {
  auto &c = run_.input;
  const auto &spec = *c.drops;
  const auto phase = c.mechanism.phase_view();
  if (!phase || phase.independent.size + 1 != c.names.size() ||
      !std::filesystem::is_regular_file(std::filesystem::symlink_status(root / spec.liquid_file)))
    return kSetup;
  auto status = parcels.bind_asset(spec, root, phase);
  if (!status) return status;
  const auto vapor = phase.transport_slot(parcels.vapor_index());
  if (vapor >= c.names.size() ||
      c.names[vapor] != phase.identity->species_names[parcels.vapor_index()])
    return kSetup;
  c.vapor_slot = int(vapor);
  SprayDomain domain;
  domain.identity = c.identity;
  domain.maximum_bytes = c.mesh.limits.max_memory_bytes_per_rank;
  const auto ns = phase.independent.size;
  fractions_.resize(ns);
  run_.ledger.phase.resize(ns + 5);
  if (run_.blocks) {
    domain.blocks = &blocks;
    domain.physical_start = c.blocks && c.blocks->physical.has_value();
    domain.ranks = run_.size;
    status = blocks.attach(run_.blocks->ports, run_.blocks->face, phase, spec.reversible);
    if (!status) return status;
    return parcels.configure_domain(domain, spec, phase, run_.geometry, run_.patch,
                                    run_.rank, {});
  }
  for (unsigned d = 0; d < 3; ++d)
    domain.periodic[d] = c.grid.boundary[d] == GasBoundary::periodic;
  for (unsigned side = 0; side < 6; ++side) {
    if (!valid_wall(c.grid.ports[side])) return kSetup;
    domain.walls[side] = wall(c.grid.ports[side]);
  }
  for (const auto &p : c.patches) {
    if (!valid_wall(p.port) || p.side >= 6 || p.immersed) return kSetup;
    if (wall(p.port) == domain.walls[p.side]) continue;
    const auto& parent = c.grid.ports[p.side];
    if (parent.kind != GasPortKind::no_slip || parent.wall_temperature != 0. ||
        p.port.kind != GasPortKind::mass_flux_inlet) return kSetup;
    const int lo[]{p.lower.x,p.lower.y,p.lower.z}, hi[]{p.upper.x,p.upper.y,p.upper.z};
    const unsigned u = p.side<2 ? 1 : 0, v = p.side<4 ? 2 : 1;
    domain.apertures.add(p.side,{lo[u],lo[v],hi[u],hi[v]},p.rows);
  }
  std::vector<std::uint8_t> region;
  if (!c.solids.empty()) {
    region.resize(run_.states.size());
    for (std::size_t i = 0; i < region.size(); ++i) region[i] = !c.grid.solid(i);
    domain.region = {region.data(), region.size()};
  }

  // A single gauge reference shared by all ranks. The pressure entering
  // the film is local and absolute, including in a backflow cell.
  GasRecovery q;
  q.primitive.fractions = {fractions_.data(), ns};
  status = c.gas.recover(c.regions.front().state, q);
  if (!status) return status;
  reference_ = q.primitive.pressure_pa;

  // Stable p, h, u, Y and rho views. Density is only used on this owner.
  const auto n = run_.patch.cells;
  const std::size_t sy = std::size_t(n.x) + 4, sz = sy * (n.y + 4);
  const auto width = sz * (n.z + 4);
  if (width > domain.maximum_bytes / sizeof(double) / (ns + 6))
    return {StatusCode::allocation_failure, 10401};
  data_.resize(width * (ns + 6));
  domain.maximum_bytes -= data_.size() * sizeof(double);
  fields_.resize(ns + 4);
  std::size_t offset = 2 + 2 * sy + 2 * sz;
  for (std::size_t i = 0; i < fields_.size(); ++i) {
    auto &f = fields_[i];
    f.base = data_.data() + offset;
    f.interior = n;
    f.ghosts = {2, 2, 2};
    f.components = i == 2 ? 3 : 1;
    f.stride_y = sy;
    f.stride_z = sz;
    f.component_stride = width;
    f.field = FieldId(i + 1);
    f.revision_domain = c.identity;
    f.storage_identity = reinterpret_cast<std::uintptr_t>(f.base);
    if (i != ns + 3) halo_.push_back({f.field, f.components});
    offset += width * f.components;
  }
  return parcels.configure_domain(domain, spec, phase, run_.geometry, run_.patch,
                                  run_.rank, {});
}

Status GasDrops::bind() {
  return parcels.configure_collective(run_.comm, {halo_.data(), halo_.size()});
}

Status initialize_gas_drops(GasRun &run, const std::filesystem::path &root) {
  auto status = output_collective_stage(run.comm, [&]() {
    run.drops = std::make_shared<GasDrops>(run);
    return Status{};
  });
  if (status && run.blocks)
    status = run.drops->blocks.sites.bind(run.comm,run.blocks->mesh,run.blocks->wet,
                                         *run.input.drops);
  if (status) status = output_collective_stage(run.comm,[&]() {
    return run.drops->configure(root);
  });
  if (status) status = run.drops->bind();
  if (status) run.input.grid.source = run.drops.get();
  return status;
}

Status GasDrops::prepare(Span<const GasFace> faces, Span<GasConserved> trial,
                         double dt, GasStepReport &report) noexcept {
  auto &c = run_.input;
  const auto agree = [&](Status s) {
    if (run_.blocks) return output_collective_status(run_.comm,s);
    return c.grid.exchange ? c.grid.exchange->agree(s) : s;
  };
  const auto ns = fractions_.size();
  ++sequence_;
  Status status;
  if (run_.blocks) {
    metric::VaporInventory inventory;
    if (blocks.reversible()) {
      inventory.cells = {trial.data, trial.size};
      if (const auto* pdf = run_.blocks->pdf.get()) {
        inventory.deviations = {pdf->trial.data(), pdf->trial.size()};
        inventory.fields = std::size_t(c.block_pdf.fields);
        inventory.stride = std::size_t(pdf->stride);
      }
    }
    status = parcels.prepare_blocks({step,sequence_,1},dt,blocks.reversible() ? &inventory : nullptr);
  } else {
    const auto n = run_.patch.cells;
    auto &p = fields_[0], &h = fields_[1], &u = fields_[2], &rho = fields_.back();
    auto *y = fields_.data() + 3;
    for (auto &f : fields_) f.revision = sequence_;
    for (std::size_t i = 0; i < faces.size; ++i) {
      if (c.grid.solid(i)) continue;
      const Int3 pos{int(i % n.x), int(i / n.x % n.y), int(i / n.x / n.y)};
      const auto &face = faces.data[i];
      const auto v = face.velocity;
      const double kinetic = .5 * (v.x*v.x + v.y*v.y + v.z*v.z);
      rho.unchecked(pos, 0) = face.density;
      p.unchecked(pos, 0) = face.pressure_pa - reference_;
      h.unchecked(pos, 0) = (face.energy_density + face.pressure_pa) / face.density - kinetic;
      u.unchecked(pos, 0) = v.x;
      u.unchecked(pos, 1) = v.y;
      u.unchecked(pos, 2) = v.z;
      for (std::size_t s = 0; s < ns; ++s)
        y[s].unchecked(pos, 0) = face.fractions.data[s];
    }
    status = parcels.prepare({step, sequence_, 1}, dt, reference_,
                                  as_const(rho), p, h, u, {y, ns});
  }
  if (!status) return status;
  const auto exchange = parcels.exchange();
  if (!exchange.available || exchange.cell_count != trial.size) status = kTransfer;
  const auto vapor = std::size_t(c.vapor_slot);
  GasRecovery q;
  q.primitive.fractions = {fractions_.data(), ns};
  auto* samples=run_.blocks?run_.blocks->pdf.get():nullptr;
  for (std::size_t i = 0; status && i < trial.size; ++i) {
    const auto &row = exchange.cells[i];
    const auto &g = row.gas;
    const auto &m = g.gas_momentum_delta_kg_m_per_s;
    const double energy = g.gas_thermochemical_enthalpy_delta_j + g.gas_kinetic_energy_delta_j;
    if (!g.gas_mass_delta_kg && !m[0] && !m[1] && !m[2] && !energy) continue;
    if (c.grid.solid(i) || !g.succeeded()) { status = kTransfer; break; }
    const double r = 1. / row.volume_m3;
    auto &a = trial.data[i];
    const GasConserved old=a;
    double old_vapor{};
    if(samples) {
      if(vapor<ns) old_vapor=a.species_density.data[vapor];
      else {
        old_vapor=a.density;
        for(std::size_t k=0;k<ns;++k) old_vapor-=a.species_density.data[k];
      }
    }
    a.density += r * g.gas_mass_delta_kg;
    a.momentum_density.x += r * m[0];
    a.momentum_density.y += r * m[1];
    a.momentum_density.z += r * m[2];
    a.energy_density += r * energy;
    // One vapor per material. A closure vapor enters through rho alone.
    if (vapor < ns)
      a.species_density.data[vapor] += r * row.gas_species_mass_delta_kg[parcels.vapor_index()];
    if (!c.gas.recover(a, q)) status = kRetry;
    if(status && samples && !samples->deposit(run_,i,old,old_vapor)) status=kRetry;
  }
  status = agree(status);
  if (status) status = parcels.stage({});
  if (status) status = agree(parcels.preflight_commit());
  if (status) report.vapor_mass_kg = exchange.gas.mass_kg;
  return status;
}

void GasDrops::commit() noexcept {
  const auto &gas = parcels.exchange().gas;
  auto &phase = run_.ledger.phase;
  phase[0] += gas.mass_kg;
  for (unsigned d = 0; d < 3; ++d) phase[1+d] += gas.momentum_kg_m_per_s[d];
  phase[4] += gas.thermochemical_enthalpy_j + gas.kinetic_energy_j;
  const auto vapor = std::size_t(run_.input.vapor_slot);
  if (vapor < fractions_.size()) phase[5+vapor] += gas.mass_kg;
  parcels.commit();
  ++step;
}
} // namespace hundun::detail
