// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "data_ports.hpp"
#include "supersonic_flux.hpp"

#include <array>
#include <vector>

namespace hundun {

namespace detail { class GasExchange; struct GasTransport; class GasReaction; class GasSource; }

// pressure_correction is executed only by the conformal block driver.
enum class GasScheme { hlle, hllc, muscl, sharp, teno, pressure_correction };
enum class GasBoundary { extrapolate, periodic };
enum class GasWallFlux { mirror, riemann, thermal };
enum class GasWallLaw { resolved, algebraic, equilibrium };
enum class GasPortKind {
  extrapolate, slip, supersonic_inlet, supersonic_outlet,
  total_inlet, pressure_outlet, characteristic, no_slip, sonic_inlet, mass_flux_inlet
};

struct GasDrive {
  double time_s{}, pressure_pa{}, temperature_k{};  // T only for a total inlet
};

struct GasPort {
  GasPortKind kind{};
  GasFace reference{};  // full inflow, reservoir at rest or exterior state
  Real3 direction{};    // inward unit vector for a total or mass inlet
  double pressure_pa{}; // static back pressure
  Real3 wall_velocity{};     // tangential m/s on a stationary plane
  double wall_temperature{}; // K, zero selects adiabatic
  GasWallLaw wall_law{GasWallLaw::resolved};
  unsigned sample_cell{1};   // counted inward, starting at the first fluid centre
  Span<const GasDrive> drive{};  // immutable data in physical time
  bool isentropic{};  // finite characteristic wave or fixed static pressure trace
  std::size_t patch_id{}; // 0 is the parent, otherwise one-based in input order
  double mass_flux_kg_m2_s{}; // positive into the domain, at prescribed static T and Y
};

// Bounds on grid planes. The occupied cell indices are [lower,upper).
struct GasSolid {
  Int3 lower{},upper{};
  GasPort wall{};
  unsigned inlet_side{6}; // outward normal of gas, 6 for a closed solid
  GasPort inlet{};
  std::array<const GasPort*,6> openings{}; // gas normal to a metered marker face
};

// Heights at both x faces, and dy/dx of both bounding walls.
struct GasColumn {
  double left{},right{},lower{},upper{};
  // Centre-to-centre slopes across each x face, at eta=0 and eta=1.
  std::array<double,2> west{},east{};
  double slope(double eta) const noexcept {
    return eta==1.?upper:lower+(upper-lower)*eta;
  }
};

struct GasGrid {
  Int3 cells{};       // x contiguous. Axes of length one are inactive.
  Real3 spacing{};    // metres, including thickness; minimum when stretched
  std::array<GasBoundary, 3> boundary{};
  std::array<GasPort, 6> ports{}; // x-, x+, y-, y+, z-, z+
  Span<const double> area_m2{};  // optional quasi-1D x-face areas, nx+1
  detail::GasExchange* exchange{};
  detail::GasTransport* transport{};
  detail::GasReaction* reaction{};
  Span<const GasSolid> solids{};
  Span<const std::uint16_t> labels{}; // owned + face halos, zero for gas
  // With no side specified this is just an occupancy test. On a gas
  // stencil, select the exposed condition by the normal OUT of the gas.
  const GasPort* solid(std::size_t i,unsigned side=6) const noexcept {
    const auto tag=labels.data?labels.data[i]:0;
    if(!tag) return nullptr;
    const auto& box=solids.data[tag-1];
    if(side<6 && box.openings[side]) return box.openings[side];
    return side<6 && side==box.inlet_side?&box.inlet:&box.wall;
  }
  Span<const Real3> widths{};  // optional, owned cells and face halos
  Real3 size(std::size_t i) const noexcept {return widths.data?widths.data[i]:spacing;}
  std::array<Span<const GasPort>,6> patches{};
  std::array<bool,6> wall_profiles{};
  bool surface_budget{};
  std::size_t port_count{}; // when enabled, six outer faces followed by external and internal patches
  Span<const GasColumn> columns{}; // one per owned x interval
  Span<const double> eta{};         // y vertices from the first owned plane
  double slope(std::size_t cell,unsigned offset) const noexcept {
    return columns.data[cell%cells.x].slope(eta.data[(cell/cells.x)%cells.y+offset]);
  }
  double path_slope(std::size_t cell,int side,bool boundary=false) const noexcept {
    const auto& col=columns.data[cell%cells.x];
    const auto j=cell/cells.x%cells.y;
    const double t=.5*(eta.data[j]+eta.data[j+1]);
    if(boundary) return col.slope(t);
    const auto& line=side<0?col.west:col.east;
    return line[0]+t*(line[1]-line[0]);
  }
  detail::GasSource* source{}; // optional transactional exchange on the fixed mesh
  // Optional signed unresolved internal energy [J/m^3] per owned cell.
  // Accepted together with U. Equal-spacing, periodic acoustic remap only.
  Span<double> thermal_moment{};
  const GasPort& port(unsigned side,std::size_t cell) const noexcept {
    const auto* face=patches[side].data;
    if(!face) return ports[side];
    const auto xy=std::size_t(cells.x)*cells.y;
    const auto row=side<2?cell/cells.x:side<4?(cell/xy)*cells.x+cell%cells.x:cell%xy;
    return face[row];
  }
};

struct GasControl {
  GasScheme scheme{GasScheme::muscl};
  double cfl{0.45};
  unsigned max_halvings{8};
  bool profile{};
  double limiter_length{};  // m, zero keeps the monotone MUSCL slope
  GasWallFlux wall_flux{GasWallFlux::thermal};
  double time_s{};  // accepted time at the start of this step
  bool acoustic{};   // experimental pressure-implicit step on a uniform Cartesian grid
  bool all_speed{};  // scale only the interior HLLC pressure dissipation
  double resolve_frequency_hz{}; // optional highest frequency of interest for pressure stepping
};

struct GasIncident {
  unsigned stage{};  // 1..3, zero if none
  std::size_t cell{};
  unsigned axis{};   // 3 denotes a cell update
  std::uint32_t detail{};
};

// Local, time-integrated resolved kinetic energy terms [J]. The
// boundary term is inward. Positive molecular and SGS work is a loss.
struct GasKineticReport {
  double initial{}, final{}, pressure{}, molecular{}, subgrid{}, transport{}, boundary{};
  double viscosity{}, heat{}, species{};  // maxima in Pa s, W/m^2, kg/(m^2 s)
};

struct GasDiffusionReport {
  // Per wall inward viscous impulse (3), conductive heat, shear work in SI.
  std::array<double,60> walls{};  // exterior planes first, then solid faces
  // Model integrals by side: area, shear magnitude, friction velocity,
  // matching height in wall units, wall reference temperature, iterations
  // and physical matching distance measured along the wall normal.
  static constexpr unsigned wall_terms=7;
  using WallData=std::array<double,6*wall_terms>;
  WallData wall_data{};
  double mass_defect{}, enthalpy_flux{}, correction{};
  double wave_rate{}, diffusion_rate{};
  GasKineticReport kinetic{};
  std::size_t cell{};
  unsigned stage{};
};

struct GasReactionReport {
  std::uint64_t active{}, low{}, high{}, crossed{}, evaluations{};
  double mass_error{}, element_error{}, roundoff{}, heat_j{};
  std::uint64_t stationary{};  // exact zero-source subset of active chemical intervals
  double complete_heat_j{},reacting_mass_kg{},sampled_mass_kg{}; // two PaSR half-steps
  std::uint64_t reused{}; // active fields sharing an identical local CVODE endpoint
  std::uint64_t refined{}; // fresh CV intervals repeated with tighter tolerances
};

struct GasStencilReport {
  // Face evaluations by the flux owner, including rejected attempts.
  std::uint64_t smooth{}, selected{}, edge{}, compression{}, material{}, outflow{}, invalid{}, replay{};
  std::uint64_t shared{}, shared_lower{}, integrated{};
  GasIncident first_edge{}, first_compression{}, first_material{}, first_outflow{};
  GasIncident first_invalid{}, first_replay{};
};

// Outer surfaces, embedded walls and embedded inlets, by outward gas normal.
// Per side: area, pressure integral, 5 net inward fluxes and wall area, times dt.
using GasSurfaceBudget=std::array<double,3*6*8>;
using GasWallProfiles=std::array<std::vector<std::array<double,6>>,6>;

// True residual of each independent pressure correction, before updating
// pressure. Each solver keeps its own equation units and norm.
struct PressureAudit {
  double relative{};
  unsigned solves{};
};

struct GasStepReport {
  double dt{}, peak_cfl{};
  unsigned pressure_iterations{}, pressure_updates{};
  PressureAudit linear{};   // accepted trial only, including all implicit stages
  // Cartesian acoustics. Whole-step maximum of the outgoing donor
  // fraction and advective CFL, separated by outcome.
  double transport_cfl{}, rejected_transport_cfl{};
  double pressure_error{};   // maximum EOS defect relative to initial pressure
  double predictor_error{};  // change in predicted velocity / local sound speed
  double conserved_error{};  // scaled change of the physical stage state
  double continuity_kg_s{};  // global max cell mass defect of the accepted pressure stage(s)
  std::size_t limiting_cell{};
  unsigned halvings{};
  // Counts include rejected trials. Boundary integrals are accepted-step only.
  std::size_t slope_cuts{}, first_order_faces{}, downgraded_faces{}, failed_cells{};
  std::size_t contact_faces{};
  double contact_pressure_low_pa{}, contact_pressure_high_pa{};
  std::size_t wave_failures{}, pressure_failures{}, energy_failures{};
  GasIncident first_face{}, first_cell{};
  // Inward integral in SI: mass, momentum x/y/z, total energy, independent species.
  std::vector<double> boundary_change;
  GasSurfaceBudget surfaces{};
  std::vector<PortFlow> ports; // accepted ports, excluding solid walls
  PortExchange port_exchange;
  GasWallProfiles profiles{}; // accepted pressure, traction and heat/work per area
  double mass_residual{},fluid_volume{}; // volume integral of squared d(rho)/dt and volume
  std::uint64_t wall_tails{};  // accepted RK faces beyond the temperature table
  double wall_impulse_x{};  // quasi-1D pressure force integrated over this step
  GasDiffusionReport diffusion{};
  GasStencilReport stencil{};
  GasReactionReport reaction{};
  std::vector<double> production; // accepted, integrated independent species in kg
  double vapor_mass_kg{}; // contribution actually deposited this step, local to this rank
  unsigned rejected_first{}, rejected_second{};
  // Opening trials only. An inadmissible step start is a hard failure.
  unsigned rejected_open_predict{}, rejected_open_correct{}, rejected_open_end{};
  std::size_t shared_faces{}, shared_downgrades{};
  double thermo_seconds{}, reconstruction_seconds{}, flux_seconds{}, update_seconds{};
};

// Optional local measurements before chemistry and retries, in inverse seconds.
// Negative peaks identify a partition without fluid cells.
struct GasStepLimit {
  std::size_t cell{}, transport_cell{};
  double wave{-1.}, advection{}, diffusion{}, transport{-1.};
};

class GasStepper {
 public:
  // A successful call commits one step, with actual dt <= max_dt.
  // A failure leaves every caller-owned conserved component unchanged.
  Status advance(const SupersonicGas& gas, const GasGrid& grid, GasControl control,
                 Span<GasConserved> state, double max_dt, GasStepReport& report,
                 GasStepLimit* limit=nullptr);

 private:
  Status acoustic(const SupersonicGas&,const GasGrid&,Span<const GasConserved>,
                  double dt,double wave,bool resolved,GasStepReport&);
  Status acoustic_endpoint(const SupersonicGas&,const GasGrid&,const GasConserved*,
                           Span<double>,Span<double>,double,GasStepReport&);
  std::vector<Real3> predictor_;
  std::vector<double> remap_; // C with halos, candidate C and trial material images
  std::vector<double> outlet_;  // latest normal iterate on the pressure plane
  // Rebound each call. No allocation in per-face or per-cell loops.
  std::vector<GasConserved> trial_;
  std::vector<GasFace> faces_;
  std::vector<GasFace> initial_faces_;
  std::vector<double> initial_fractions_;
  std::vector<double> species_, rates_, boundary_;
  std::vector<double> outgoing_, incoming_, stencil_;
  std::vector<double> quadrature_, line_;
  GasWallProfiles wall_stage_;
  std::vector<PortFlow> port_stage_;
  PortExchange exchange_stage_;
  std::vector<unsigned char> troubled_;
};

}  // namespace hundun
