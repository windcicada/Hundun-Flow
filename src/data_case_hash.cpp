// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_hash_detail.hpp"

#include <cstdint>
#include <vector>

namespace hundun::case_input {

void hash_real3(Hash64& hash, const Real3& value) noexcept {
  hash.real(value.x);
  hash.real(value.y);
  hash.real(value.z);
}

void hash_mesh(Hash64& hash, const CartesianMeshSpec& mesh) noexcept {
  hash.integer(static_cast<std::uint8_t>(mesh.kind));
  hash_real3(hash, mesh.lower);
  hash_real3(hash, mesh.upper);
  hash.integer(static_cast<std::uint8_t>(mesh.has_exact_cells ? 1U : 0U));
  if (mesh.has_exact_cells) {
    hash.integer(mesh.exact_cells.x);
    hash.integer(mesh.exact_cells.y);
    hash.integer(mesh.exact_cells.z);
  }
  hash.integer(static_cast<std::uint8_t>(mesh.has_base_spacing ? 1U : 0U));
  if (mesh.has_base_spacing) {
    hash_real3(hash, mesh.base_spacing);
  }
  hash_real3(hash, mesh.minimum_spacing);
  hash.real(mesh.max_growth_ratio);
  hash.integer(static_cast<std::uint16_t>(mesh.focus_regions.size()));
  for (const FocusRegionSpec& focus : mesh.focus_regions) {
    hash_real3(hash, focus.lower);
    hash_real3(hash, focus.upper);
    hash_real3(hash, focus.target_spacing);
  }
  hash.integer(mesh.limits.max_global_cells);
  hash.integer(mesh.limits.max_memory_bytes_per_rank);
  if (mesh.kind == GeometryKind::runtime_axes_v1) {
    hash.text(mesh.axes_file.generic_string());
    for (const auto& axis : mesh.runtime_faces) {
      hash.integer(static_cast<std::uint64_t>(axis.size()));
      for (const double coordinate : axis) {
        hash.real(coordinate);
      }
    }
  }
}

void hash_transported_scalars(
    Hash64& hash,
    const std::vector<TransportedScalarSpec>& scalars) noexcept {
  hash.integer(static_cast<std::uint16_t>(scalars.size()));
  for (const TransportedScalarSpec& scalar : scalars) {
    hash.text(scalar.stable_name);
    hash.integer(static_cast<std::uint8_t>(scalar.role));
    hash.real(scalar.molecular_schmidt);
    hash.real(scalar.turbulent_schmidt);
  }
}

void hash_boundary(Hash64& hash, const BoundaryFaceSpec& face) noexcept {
  hash.integer(static_cast<std::uint8_t>(face.flow_kind));
  hash.integer(static_cast<std::uint8_t>(face.thermal_kind));
  hash_real3(hash, face.velocity);
  hash_real3(hash, face.direction);
  hash_real3(hash, face.backflow_velocity);
  hash.real(face.mass_flow_rate);
  hash.real(face.pressure);
  hash.real(face.temperature);
  hash.real(face.total_pressure);
  hash.real(face.total_temperature);
  hash.real(face.backflow_temperature);
  hash.real(face.heat_flux);
  hash.real(face.relaxation);
  hash.real(face.mach_limit);
  hash.integer(static_cast<std::uint8_t>(face.allow_backflow ? 1U : 0U));
  hash.integer(static_cast<std::uint16_t>(face.scalars.size()));
  for (const ScalarBoundarySpec& scalar : face.scalars) {
    hash.text(scalar.stable_name);
    hash.integer(static_cast<std::uint8_t>(scalar.kind));
    hash.real(scalar.value);
    hash.integer(static_cast<std::uint8_t>(scalar.backflow_kind));
    hash.real(scalar.backflow_value);
  }
}

void hash_schemes(Hash64& hash, const SchemeSpec& value) noexcept {
  hash.integer(static_cast<std::uint8_t>(value.momentum));
  hash.integer(static_cast<std::uint8_t>(value.enthalpy));
  hash.integer(static_cast<std::uint8_t>(value.species));
  hash.integer(static_cast<std::uint8_t>(value.passive_scalar));
  hash.integer(static_cast<std::uint8_t>(value.diffusion));
  hash.real(value.limiter);
}

void hash_solver(Hash64& hash, const SolverSpec& value) noexcept {
  hash.real(value.pressure.absolute_tolerance);
  hash.real(value.pressure.relative_tolerance);
  hash.integer(value.pressure.maximum_iterations);
  hash.integer(value.pressure.true_residual_interval);
  hash.integer(value.pressure.krylov_restart);
  if (value.pressure.algorithm != LinearAlgorithm::fgmres ||
      value.pressure.mg_correction_scaling !=
          MgCorrectionScaling::residual_minimizing) {
    hash.integer(static_cast<std::uint8_t>(value.pressure.algorithm));
    hash.integer(
        static_cast<std::uint8_t>(value.pressure.mg_correction_scaling));
  }
  hash.real(value.terminal.eos);
  hash.real(value.terminal.continuity);
  hash.real(value.terminal.closed_mass);
  hash.real(value.terminal.gauge);
}

void hash_time(Hash64& hash, const TimeControlSpec& value) noexcept {
  if (value.convective_cfl_definition != ConvectiveCflDefinition::outgoing_sum) {
    hash.integer(UINT64_C(0x43464c4445463031));
    hash.integer(static_cast<std::uint8_t>(value.convective_cfl_definition));
  }
  hash.integer(static_cast<std::uint8_t>(value.control));
  hash.integer(static_cast<std::uint8_t>(value.scheme));
  hash.real(value.initial_dt);
  hash.real(value.minimum_dt);
  hash.real(value.maximum_dt);
  hash.real(value.convective_cfl);
  hash.real(value.viscous_cfl);
  hash.real(value.thermal_cfl);
  hash.real(value.species_cfl);
  hash.real(value.acoustic_cfl);
  hash.real(value.maximum_growth);
  hash.real(value.retry_factor);
  hash.integer(value.maximum_retries);
  hash.real(value.minimum_bdf_ratio);
  hash.real(value.maximum_bdf_ratio);
  if (value.convective_cfl_margin > 0.0) {
    hash.integer(UINT64_C(0x43464c42414e4431));
    hash.real(value.convective_cfl_margin);
  }
}

}  // namespace hundun::case_input
