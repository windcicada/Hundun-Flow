// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "app.hpp"
#include "flow_pressure_stage_detail.hpp"
#include "io_block_plan_detail.hpp"
#include "mesh_refine_detail.hpp"
#include "mesh_subcells_detail.hpp"
#include "spray_energy_detail.hpp"
#include "thermo_stream_detail.hpp"
#include "thermo_remap_detail.hpp"
#include "mpi_supersonic_detail.hpp"
#include "supersonic_transport_detail.hpp"
#include "chem_material_detail.hpp"
#include "supersonic_reaction_detail.hpp"

#include <array>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

struct yyjson_val;

namespace hundun::detail {

// All spans in gas and boundary states are bound to owned arrays. The
// closure species is always the last entry in names, never transported.
struct GasRegion {
  Real3 lower{}, upper{};
  GasConserved state{};
  std::vector<double> density;
  unsigned stream{};
};

struct GasPatch {
  unsigned side{};
  Int3 lower{},upper{};
  GasPort port;
  std::vector<double> fractions;
  std::optional<InletSwirl> swirl;
  bool immersed{};
  InletRows rows;
};

struct GasChannel final : SnapshotCoordinates {
  bool mapped{};
  struct Station {int index; double x,lower,upper;};
  std::vector<Station> stations;
  std::vector<double> lower,upper,eta;
  std::vector<GasColumn> columns;
  const CartesianGeometryPlan* geometry{};
  Real3 vertex(Int3 index) const noexcept override;
  Real3 centre(Int3 index) const noexcept override;
  Real3 face(Int3 cell,unsigned side,double& area) const noexcept;
};

// Equal-mass samples evolve deviations from the finite-volume carrier.
// Independent species followed by total energy per sample (SI).
struct GasPdf {
  int fields{},fuel{},oxidizer{};
  double cd{},spread{};
  std::uint64_t seed{};
  bool coast{},root{},dynamic{};
  double weak{};
  int sign{};
  std::array<int,8> stream{};
  int extra(int width) const {return fields*(width-4)+(root?4:0);}
};

// A finite orifice plate. Normal faces lie on the base lattice, while
// both transverse cuts can lie strictly inside a cell (base cell units).
struct GasOrifice {
  int first{},last{};
  double lo[2]{},hi[2]{};
};

struct GasMeshPlan {
  bool kapila{},thermal_moment{};
  bool pressure{};  // CPU composite GKC, with MUSCL traces
  bool nested{};    // inner face corrections require a full stage check
  bool hybrid{};    // blend whole interior fluxes, including pressure work
  // Layout: conserved gas, optional internal-energy moment, samples, roots.
  int sample_begin(int width) const {return width+int(thermal_moment);}
  std::array<GasFeed,2> feed;
  GasOrifice orifice;
  GasPdf pdf;
  GasSpray spray;
  int block{};  // zero keeps native fixed partitions
  bool region_seed{},profile{};
  unsigned interval{},hold{}; // maximum accepted steps between tags, retained tag intervals
  double period_s{}; // optional physical tagging period, anchored at time zero
  double refine_jump{},coarsen_jump{};
  double reactor_setup{-1.},reactor_slot{}; // regrid work in samples + RHS calls, absent by default
  std::vector<double> inverse_species_scale; // in gas order, including closure
  double max_fuel_variance_loss{-1.}; // local mass-fraction variance, disabled when absent
  std::vector<FineBox> fine;
  Subcells subcells;
  bool protect_walls{true};
  bool refined() const {return !fine.empty() || !subcells.mixed.empty() || interval;}
  int ratio(int n) const {return n>1?subcells.ratio:1;}
};

struct GasSampling {
  std::vector<Real3> points;
  std::uint64_t first{1}, interval{1};
};
struct GasCase {
  GasSampling sampling;
  std::shared_ptr<BlockPlan> blocks;
  GasPdf block_pdf;
  GasMeshPlan amr;
  std::optional<SpraySpec> drops;
  int vapor() const noexcept { return drops ? vapor_slot : amr.spray.vapor; }
  int vapor_slot{-1};
  CartesianMeshSpec mesh;
  GasChannel channel;
  SupersonicGas gas;
  GasMechanism mechanism;
  GasReaction reaction;
  std::string phase, digest, rates;
  bool transport_budget{};
  bool thermal_moment{};
  std::filesystem::path velocity_file;
  GasTransport transport;
  GasGrid grid;
  GasControl control;
  PressureWindow pressure_window() const noexcept {
    return {control.resolve_frequency_hz,amr.hybrid || (blocks && blocks->hybrid),
            blocks && blocks->time==PressureTime::imex};
  }
  PlanFingerprint identity{};
  std::vector<std::string> names;
  std::array<std::vector<double>,6> compositions;
  std::vector<GasPatch> patches;
  std::vector<std::vector<GasDrive>> drives;
  std::array<std::vector<GasPort>,6> ports;
  std::array<bool,6> has_wall{};
  bool implicit_wall{};  // a physical wall with no explicit flux in the input
  std::vector<GasRegion> regions;
  const GasRegion& region(Real3 centre) const noexcept {
    const auto* source=&regions.front();
    for(std::size_t j=1;j<regions.size();++j) {
      const auto& box=regions[j];
      const auto l=box.lower,h=box.upper;
      if(centre.x>=l.x && centre.x<h.x && centre.y>=l.y && centre.y<h.y &&
         centre.z>=l.z && centre.z<h.z) source=&box;
    }
    return *source;
  }
  const GasConserved& initial(Real3 centre) const noexcept {
    return region(centre).state;
  }
  std::vector<double> areas;
  std::vector<GasSolid> solids;
  std::string wall_table, inlet_table;
  std::string fluid_marker; // global input released once local labels are built
  std::vector<std::vector<double>> inlet_fractions;
  std::vector<std::uint16_t> labels;
  std::vector<Real3> widths;
};

struct GasLedger {
  // Per-rank SI integrals; only accepted RK steps contribute.
  std::vector<double> initial, boundary, production;
  std::vector<double> phase; // fixed mesh: mass, momentum, energy, independent species
  std::vector<double> roundoff; // boundary, wall impulse, production
  double wall{}, last_dt{};
  std::uint64_t retries{}, cuts{}, failed{}, shared{}, reduced{}, contacts{};

  // Large opposing impulses can nearly cancel on reduction. Keep the local
  // Kahan carry across steps and include the old carry when merging shards.
  void add(const std::vector<double>& flux,double force,const std::vector<double>& formed,
           const double* prior=nullptr) noexcept {
    std::size_t slot=0;
    auto update=[&](double& total,double change) {
      auto& error=roundoff[slot];
      auto sum=[&](double value) {
        const double delta=value-error;
        const double next=total+delta;
        error=(next-total)-delta;
        total=next;
      };
      sum(change);
      if(prior && prior[slot]!=0.) sum(-prior[slot]);
      ++slot;
    };
    for(std::size_t k=0;k<boundary.size();++k) update(boundary[k],flux[k]);
    update(wall,force);
    for(std::size_t k=0;k<production.size();++k) update(production[k],formed[k]);
  }
};

class GasHierarchy;
class GasDrops;
struct BlockRun;
struct GasProbes;
struct GasRun {
  std::shared_ptr<GasProbes> probes;
  std::shared_ptr<GasHierarchy> hierarchy;
  std::shared_ptr<BlockRun> blocks;
  // Compact wet-cell ordering on native hexahedral blocks.
  std::vector<double> volumes;
  std::uint64_t wet_identity{};
  std::shared_ptr<GasDrops> drops;
  bool trace{};
  MPI_Comm comm{MPI_COMM_NULL};
  int rank{}, size{};
  GasCase input;
  // Keep checkpoint-bound input untouched, including the configured schedule.
  std::optional<bool> striped_override;
  bool striped_chemistry() const noexcept {
    return striped_override.value_or(input.blocks && input.blocks->striped);
  }
  CartesianGeometryPlan geometry;
  MeshPatch patch;
#ifndef HUNDUN_AMREX_RUNNER
  GasExchange exchange;
#endif
  GasStepper stepper;
  GasStepReport step;
  std::vector<GasConserved> states;
  std::vector<double> moments;
  std::vector<double> samples; // accepted wet-cell deviations and optional root history
  GasConserved resolved(std::size_t i) const noexcept {
    return moments.empty()?states[i]:remap::resolved(states[i],moments[i]);
  }
  std::size_t stored_width() const noexcept {
    return ledger.boundary.size()+std::size_t(input.thermal_moment)+
      std::size_t(input.block_pdf.extra(int(ledger.boundary.size())));
  }
  std::vector<double> densities;
  GasLedger ledger;

  Span<GasConserved> view() noexcept { return {states.data(),states.size()}; }
};

Status bind_probes(GasRun&,const ApplicationRunOptions&,ApplicationRunReport&);
Status sample_gas(GasRun&,const ApplicationRunOptions&,ApplicationRunReport&,bool final);
Status save_probes(const GasRun&,const std::filesystem::path&,ApplicationRunReport&);
Status read_gas_case(const std::filesystem::path& root, GasCase& input);
Status initialize_blocks(GasRun&,const ApplicationRunOptions&,ApplicationRunReport&);
Status advance_blocks(GasRun&,double ceiling,std::uint64_t next_step);
Status trace_blocks(const GasRun&,std::uint64_t step,std::uint64_t elapsed_ns);
Status write_block_fields(const GasRun&,const ApplicationRunOptions&,ApplicationRunReport&,
                          const std::vector<std::string>&,const std::vector<double>&);
Status initialize_gas(GasRun& run,const std::filesystem::path* field=nullptr);
Status initialize_gas_drops(GasRun&,const std::filesystem::path&);
Status write_gas_drops(GasRun&,const std::filesystem::path&,ApplicationRunReport&);
RestartCellRecordsView gas_drops_snapshot(const GasRun&);
std::size_t gas_drops_capacity(const GasRun&);
Status restore_gas_drops(GasRun&,std::uint64_t,RestartCellRecordsView);
#if defined(HUNDUN_AMREX)
Status initialize_amrex(GasRun&,const ApplicationRunOptions&,ApplicationRunReport&);
Status advance_amrex(GasRun&,double,std::uint64_t);
Status output_amrex(GasRun&,const ApplicationRunOptions&,ApplicationRunReport&,
                    bool monitor,bool diagnostics,bool plot,bool restart);
#endif
bool read_streams(yyjson_val*,GasCase&);
bool read_orifice(yyjson_val*,GasCase&);
bool gas_keys(yyjson_val* obj,std::initializer_list<std::string_view> allowed);
bool gas_regions(yyjson_val* root,GasCase& input);
bool gas_ports(yyjson_val* root,GasCase& input);
bool read_gas_fractions(yyjson_val*,const GasCase&,std::vector<double>&);
bool read_gas_state(yyjson_val*,const GasCase&,GasRegion&,GasFace*,std::vector<double>*);
bool read_block_plan(yyjson_val*,const std::filesystem::path&,GasCase&);
Status bind_gas_ports(GasRun& run);
bool gas_mesh(yyjson_val* root,GasCase& input);
bool gas_channel(yyjson_val* list,GasCase& input);
Status gas_widths(GasRun& run);
Status sync_gas_widths(GasRun& run);
bool gas_solids(yyjson_val* list,GasCase& input);
Status label_gas_cells(GasRun& run);
Status sync_gas_solids(GasRun& run);
Status write_gas_surfaces(GasRun& run,const ApplicationRunOptions& options,
                          ApplicationRunReport& report);
Status write_gas_profiles(GasRun& run,const ApplicationRunOptions& options,
                          ApplicationRunReport& report);
Status write_gas_residual(GasRun& run,const ApplicationRunOptions& options,
                          ApplicationRunReport& report);
Status load_gas_velocity(GasRun& run);
// Bytes of complete conserved cells only. A batch reads at most one old
// shard per new rank. The coverage map spans all batches of the restart.
struct GasRemap {
  std::vector<std::uint8_t> cells,covered;
  Status exchange(const GasRun& run,const MeshPatch& old,const std::uint8_t* payload);
};
Status write_gas_restart(GasRun& run, const std::filesystem::path& root,
                         ApplicationRunReport& report);
Status read_gas_restart(GasRun& run, const std::filesystem::path& dir,
                        ApplicationRunReport& report);
Status write_gas_fields(GasRun& run, const ApplicationRunOptions& options,
                        ApplicationRunReport& report);
Status write_gas_balance(GasRun& run, const ApplicationRunOptions& options,
                         ApplicationRunReport& report, bool monitor, bool diagnostics);
void integrate_gas(const GasRun& run, std::vector<double>& integrals);

}  // namespace hundun::detail
