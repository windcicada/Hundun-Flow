// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "io_coast_screen_detail.hpp"
#include "chem_coast_detail.hpp"
#include <array>
#include <filesystem>

namespace hundun::detail {

struct CoastBlock;
struct CoastFuel;
struct CoastInitial;
struct CoastMesh;
struct ReactingModel;

struct CoastBoundary {
  std::vector<CoastPatchFlow> flows;
  int air_faces{}, fuel_cells{}, outlet_faces{};
  double oxygen_rate{};  // Prescribed O2 uptake from the air patches [kmol/s].
  float air_rate{}, fuel_rate{}, fuel_speed{}, reference_speed{}, sound_speed{};
  // Flow and scalar slots followed by temperature [K], pressure [Pa] and density.
  std::array<float, JlSpecies::patch> initial{}, fuel{};
};

// Collective. Call after read_coast_mesh and thermal setup. Constructs the
// static boundary tables, cell selection and reference time before restart.
CoastBoundary read_coast_boundary(CoastBlock& a, const CoastMesh& mesh,
                                  const std::filesystem::path& config,
                                  const ReactingModel& model, float cs0,
                                  const CoastFuel& feed);

void start_coast_fields(CoastBlock&, const CoastBoundary&, const CoastInitial&, const ReactingModel&);

// Local. The caller selects the original inlet during import and the
// configured projection inlet during sweeps. Routed meshes own their patches.
void apply_coast_air_flux(CoastBlock& a);

// Collective. Once after importing a Fortran restart and reconstructing rho.
// A native checkpoint already has its accepted velocities and face fluxes.
void init_coast_flux(CoastBlock& a, const CoastBoundary& bc);

}  // namespace hundun::detail
