// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace hundun::detail {

struct GasCase;

struct PhysicalInput {
  std::filesystem::path file;
  std::string sha256;
};

struct PhysicalPart {
  std::uint64_t wet{},parcels{};
  std::filesystem::path gas,drops;
  std::string gas_sha256,drops_sha256;
};

struct PhysicalMeter {
  std::uint64_t id{},ordinal{};
  double residual_kg{};
};

struct PhysicalManifest {
  std::uint64_t gas_step{},spray_step{};
  double time_s{};
  std::vector<PhysicalPart> parts;
  std::vector<PhysicalMeter> meters;
};

// New initial states only. Native restarts no longer need the source files.
// The local loader must check its wet count, payload size and byte digest.
bool read_physical(const GasCase&,PhysicalManifest&);

}  // namespace hundun::detail
