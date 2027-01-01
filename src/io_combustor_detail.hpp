// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"
#include "chem_activation.hpp"
#include "mesh_refine_detail.hpp"
#include "mesh_subcells_detail.hpp"
#include "io_block_files_detail.hpp"
#include "io_physical_detail.hpp"
#include "data_profile_detail.hpp"
#include "bc_solid_detail.hpp"
#include "bc_swirl_detail.hpp"
#include "chem_material_detail.hpp"
#include "physics.hpp"
#include "portable.hpp"
#include <iosfwd>
#include <optional>

#include <array>
#include <filesystem>
#include <map>
#include <string>
#include <string_view>
#include <vector>

struct yyjson_val;
namespace hundun::detail {

Status prepare_case(const std::filesystem::path& input,
                    const std::filesystem::path& output,
                    std::string_view solver={}) noexcept;

// Shared by preparation, the managed start/resume commands and both drivers.
void write_case_inputs(const std::filesystem::path&, const std::vector<std::string>&);
void record_case_inputs(const std::filesystem::path&);
std::string check_case_inputs(const std::filesystem::path&,
                              const std::vector<std::string>&, const std::filesystem::path&);
std::string projected_case_inputs(const std::filesystem::path&, int, const char* const*);
Status publish_case_inputs(const std::filesystem::path&, std::string_view) noexcept;

namespace combustor {

// Units are SI. Full mass fractions, names and weights have the same
// order, with the dependent component last. The NASA table keeps the
// original mechanism order. No field or face indices cross this boundary.
struct Stream {
  std::vector<double> mass;
  std::vector<std::string> combustibles;
};

struct Premix {
  std::string fuel,oxidizer;
  double phi{},stoich_ratio{},fuel_fraction{};
  double split_kg_s{}; // only set for a separately metered pair of inlets

  double fuel_kg_s() const { return split_kg_s*fuel_fraction; }
  double oxidizer_kg_s() const { return split_kg_s*(stoich_ratio/(phi+stoich_ratio)); }
};

struct MassInlet {
  Real3 direction{};
  double rate_kg_s{}, flux_kg_m2_s{};
  std::string split_from;
  std::optional<InletSwirl> swirl;
  std::optional<AxisSwirl> rotation;
};

struct State {
  std::string stream;
  Real3 velocity{};
  double pressure{}, temperature{};
  std::optional<MassInlet> supply;
};

enum class Port { inlet, pressure_outlet, slip, no_slip, periodic };

struct Face {
  Port kind{};
  State state;  // For an outlet this is the external (backflow) state.
  double open_area_m2{};
  double reference_kg_s{};  // static inlet state or signed initial outlet flux
  std::optional<double> wall_temperature{};  // K, absent for an adiabatic wall
  bool background_active{true};  // false for velocity inlets fully covered by patches
  bool perforated{};  // no-slip plane with explicit metered openings only
  double wall_area_m2{};   // exposed wet strips outside the metered windows
  bool isentropic{};  // prescribe the static pressure even on reverse flow
  double inlet_area_m2{};  // subset of the exposed area on a perforated plane
};

inline constexpr const char* sides[]{"x-","x+","y-","y+","z-","z+"};

struct InletPatch {
  unsigned face{};
  std::uint32_t zone{}; // optional input group, scoped to this exterior side
  std::array<double,2> lower{}, upper{};
  std::array<std::int32_t,4> window{};
  State state;
  bool remainder{},immersed{};
  double open_area_m2{},reference_kg_s{};
  InletRows rows;
};

struct Hierarchy {
  int block_cells{};
  bool region_seed{},thermal_moment{},profile{};
  std::vector<FineBox> fine;
  std::string adapt_json,subcell_digest;
  Subcells subcells;
};

// Physical fuel sources are resolved once, before either native deck is written.
// A vapor component has no inlet index and adds no mass flow at a boundary.
struct FuelSources {
  struct Inlet {
    std::string stream;
    unsigned face{};
    std::size_t patch{};  // One based. Zero selects the background face.
  };
  std::vector<Inlet> inlets;
  std::vector<std::string> species;
  bool separate_vapor{};
};

struct SprayInput {
  SpraySpec plan;
  std::string vapor;
  bool combustible{};
  std::string evaporation{"abramzon_sirignano"};
  double liquid_enthalpy{}, reference_k{}, tension{};
  double max_cfl{0.5},max_exchange_step_s{};
  int block_cells{16};
  bool fixed{};
};

struct Region {
  std::uint32_t zone{};  // Input label only. Solver states use the resolved stream and temperature.
  Int3 lower{},upper{};  // half open in global base cell indices
  Real3 lo_m{},hi_m{};
  State state;
  double volume_m3{},density{},enthalpy{};
  std::array<double,6> opening_m2{};
};

struct GasProfile : InitialProfile {
  std::string stream,feed;
  std::uint64_t active{};
  double peak{};
};

struct Startup {
  double volume_m3{},mass_kg{};
  double density{},enthalpy{},cp{};
  double metered_kg_s{},velocity_kg_s{},outward_kg_s{},liquid_kg_s{};
  bool open{};
};

// Selected once while reading the physical input. Adapter defaults that
// depend on the formulation must be resolved before writing either deck.
struct GasModels {
  enum class Reactor { none, finite_rate_mean, constant_volume };
  enum class Diffusion { mixture_averaged, constant_schmidt };

  Reactor reactor{Reactor::none};
  std::optional<double> mixing_c_z;
  double max_mixing_step_s{};
  GasTolerances integration;
  bool striped{};
  unsigned progress{};
  std::string transport{"mixture"};
  Diffusion diffusion{Diffusion::mixture_averaged};
  double molecular_schmidt{}; // Used only for constant_schmidt.
  TurbulencePlanSpec turbulence{TurbulenceKind::none};

  bool reacting() const noexcept { return reactor!=Reactor::none; }
  bool fixed_schmidt() const noexcept { return diffusion==Diffusion::constant_schmidt; }
  const char* reactor_name() const noexcept {
    if(mixing_c_z) return "pasr_algebraic_v1";
    switch(reactor) {
      case Reactor::none: return "none";
      case Reactor::finite_rate_mean: return "finite_rate_mean";
      case Reactor::constant_volume: return "constant_volume";
    }
    return "invalid";
  }
  const char* diffusion_name() const noexcept {
    if(transport=="inviscid") return "none";
    return fixed_schmidt()?"constant_schmidt":"mixture_averaged";
  }
};

struct MarkerZone {
  std::string name;
  std::vector<int> markers;
  int layers{1};
  Port kind{};
  State state;
  bool normal{};
  OutletResponse response{};
};

struct BlockInput {
  bool linear{};
  PressureTime time{};
  bool hybrid{};
  bool nested{};
  bool receiver{};  // IMEX variant, also requires the nested work buffers
  bool local_opening_step{};
  bool passive_opening_step{};
  bool segmented{};
  bool acoustic_wall{};
  PressureTolerances tolerances{};
  double frequency_hz{};
  std::optional<BlockSeed> seed;
  std::optional<PhysicalInput> physical;
  BlockFiles files;
  BlockWalls walls;
  std::vector<MarkerZone> zones;
};

struct Setup {
  std::optional<BlockInput> blocks;
  bool pressure_based{},layer_pressure{},layer_hybrid{},layer_nested{};
  double layer_frequency_hz{};
  std::string density_scheme{"muscl"};
  std::string pdf, sampling;
  bool teno() const noexcept { return !pressure_based && density_scheme=="teno"; }
  bool enthalpy_state() const noexcept { return pressure_based && !blocks && !layer_pressure; }
  bool block_pressure() const noexcept { return pressure_based && blocks.has_value(); }
  GasModels gas;
  ReactionRange reaction_range;
  bool min_explicit{},max_explicit{};
  FuelSources fuels;
  std::string phase, digest, closure;
  ThermophysicalSpec thermo;
  std::vector<std::string> names;
  std::vector<double> weights;
  std::vector<std::string> element_names;
  std::vector<double> elements,reference_h;
  double reference_temperature{};
  std::map<std::string, Stream> streams;
  std::map<std::string, Premix> premixes;
  std::vector<double> oxygen_demand; // kmol of O atoms per kg, transport order
  struct {
    std::string source, inputs, digest;
    std::uint64_t step{};
    double time{},energy{};
  } field;
  std::optional<GasProfile> profile;
  State initial;
  std::vector<Region> regions;
  Startup startup;
  Int3 cells{};
  Real3 origin{}, length{}, min_spacing{}, max_spacing{};
  std::string axes_digest, marker_digest;
  std::size_t fluid_cells{};
  double max_growth{1.};
  std::array<Face,6> faces{};
  std::vector<InletPatch> patches;
  std::vector<WallHeat> internal_walls;
  std::vector<WallFace> internal_inlets;
  Hierarchy hierarchy;
  std::optional<SprayInput> spray;
  std::string output;
  std::uint64_t steps{}, restart_interval{}, output_interval{}, diagnostics_interval{};
  double max_dt{},end_time{};
};

using Path=std::filesystem::path;
GasProfile profile_settings(yyjson_val*,const Setup&);
void prepare_profile(yyjson_val* spec,const Path& stage,const CartesianMeshSpec& mesh,
                     Setup& setup,GasMechanism& gas);
void prepare_initial_field(yyjson_val*,const Path&,const Path&,Setup&);
void prepare_fuels(Setup& s);
State marker_state(yyjson_val*,const Setup&,const std::string&,Port);
void prepare_blocks(yyjson_val*,const Path&,const Path&,Setup&);
void marker_metadata(std::ostream& out,const Setup& s);
void prepare_mixtures(Setup& s,const portable::GasIdentity& gas);
void prepare_inlets(const CartesianMeshSpec& mesh,Setup& setup,
                    std::string_view fluid={});
void prepare_walls(yyjson_val* walls,const Path& root,const Path& staging,
                   const CartesianMeshSpec& mesh,std::string_view mask,Setup& setup);
std::vector<WallFace> read_face_zones(const Path& path,Int3 cells);
State internal_state(yyjson_val* row,const Setup&,unsigned side);
void prepare_internal_inlets(yyjson_val*,const Path& root,const Path& stage,
                             const CartesianMeshSpec&,std::string_view mask,Setup&);
void check_split_rates(const Setup& s);
void prepare_obstacles(yyjson_val* spec,yyjson_val* walls,yyjson_val* inlets,
                       const Path& root,const Path& staging,
                       const CartesianMeshSpec& mesh,Setup& setup);
void prepare_spray(yyjson_val* root, const Path& staging, Setup& setup,
                   portable::GasQueryProvider& gas);
void write_spray_input(std::ostream& out,const Setup& setup);
Setup read_setup(const Path& input,const Path& staging,std::string_view solver);
void write_pressure(const Setup& setup,const Path& staging);
void write_density(const Setup& setup,const Path& staging);
void write_common(const Setup& setup,const Path& staging);

}  // namespace combustor
}  // namespace hundun::detail
