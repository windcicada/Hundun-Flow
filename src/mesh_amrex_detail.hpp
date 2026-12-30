// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <AMReX_AmrCore.H>
#include <AMReX_BoxIterator.H>
#include <AMReX_MultiFab.H>
#include <AMReX_FluxRegister.H>
#include <AMReX_iMultiFab.H>
#ifdef AMREX_USE_GPU
#include <AMReX_CArena.H>
#include <AMReX_FabArrayUtility.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>
#include <AMReX_VisMF.H>
#include "mpi_compat_detail.hpp"
#include "thermo_caloric_detail.hpp"
#else
#include "pdf_work_detail.hpp"
#include "discrete_material_detail.hpp"
#include <cmath>
#include <limits>
#endif

#include "supersonic_case_detail.hpp"
#include "mesh_block_detail.hpp"
#include "supersonic_stage_detail.hpp"

namespace hundun::detail {
namespace ax=amrex;
static_assert(AMREX_SPACEDIM==3 && sizeof(ax::Real)==sizeof(double));

inline Int3 tuple(const ax::IntVect& v) { return {v[0],v[1],v[2]}; }
inline Real3 spacing(const ax::Geometry& g) {
  return {g.CellSize(0),g.CellSize(1),g.CellSize(2)};
}
inline MeshBlock block_view(const ax::Box& valid,const ax::Box& storage,const ax::Geometry& g) {
  return {tuple(valid.smallEnd()),tuple(valid.size()),tuple(storage.smallEnd()),tuple(storage.size()),
          {g.ProbLo(0),g.ProbLo(1),g.ProbLo(2)},spacing(g)};
}
inline GasConserved cell(const ax::Array4<const double>& a,const ax::IntVect& i,
                         Span<double> species,bool thermal_moment=false) {
  for(std::size_t k=0;k<species.size;++k) species.data[k]=a(i,5+int(k));
  // E is the conserved total. Only the single-temperature EOS/kinetics
  // view excludes the signed unresolved internal energy (J/m^3).
  const double energy=a(i,4)-(thermal_moment?a(i,5+int(species.size)):0.);
  return {a(i,0),{a(i,1),a(i,2),a(i,3)},energy,species};
}

// Auxiliary face columns start after the ordinary conserved fluxes.
// If transport is on, the advective species fluxes follow these columns.
enum ThermalFlux {
  carried_internal, carried_pressure, carried_last, carried_extra,
  material_jump, pressure_jump, thermal_flux_slots
};

#ifndef AMREX_USE_GPU
// Use the same validated complement as the primitive EOS. Carrier mass
// can then be integrated as the sum of all advected partial densities.
inline double last_density(const GasFace& q) {
  double sum{};
  for(std::size_t k=0;k<q.fractions.size;++k) sum+=q.fractions.data[k];
  return q.density*(1.-sum);
}
// A symmetric pair of nonnegative traces can use at most twice its
// donor inventory. Only cancel roundoff in the complement, leaving any
// finite deficit to the stage's original positivity test.
inline double last_trace(const GasFace& face,double donor,double density) {
  const double mass=last_density(face);
  const double roundoff=8.*(1+face.fractions.size)*std::numeric_limits<double>::epsilon()*density;
  return mass>2.*donor && mass-2.*donor<=roundoff?2.*donor:mass;
}
enum ThermalSlot {
  start_pressure, current_pressure, internal_average, restriction_share, start_last, current_last, thermal_slots
};

// With n = rho R = p/T, [p] = T_bar [n] + n_bar [T]. Opposite
// contributions cancel at a material contact. They reinforce one
// another under compression of a single gas. Only the new subcell
// energy defect is apportioned, never p or the conserved energy.
struct ThermalJump {
  double material{},pressure{};
  void add(double pl,double tl,double pr,double tr) {
    const double nl=pl/tl,nr=pr/tr;
    const double x=.5*(tl+tr)*(nr-nl),y=.5*(nl+nr)*(tr-tl);
    if((x<0. && y>0.) || (x>0. && y<0.))
      material+=2.*std::fmin(std::abs(x),std::abs(y));
    pressure+=std::abs(pr-pl);
  }
  double share() const {
    if(pressure==0.) return 1.;
    const double scale=std::fmax(material,pressure);
    const double a=material/scale,b=pressure/scale;
    return a*a/(a*a+b*b);
  }
  static double blend(double fraction,double passive,double mixed) {
    return fraction==1.?mixed:passive+fraction*(mixed-passive);
  }
};

inline double internal_density(const ax::Array4<const double>& a,const ax::IntVect& i) {
  return a(i,4)-.5*(a(i,1)*a(i,1)+a(i,2)*a(i,2)+a(i,3)*a(i,3))/a(i,0);
}

// Signed coefficients (m/s) multiplying density and volume fraction.
struct GasTraces;
enum class PortMaterial;
struct FaceWeights {
  double mass_left,mass_right,volume_left,volume_right;
};
FaceWeights face_weights(const GasFace&,const GasFace&,int,GasWave,const GasFlux&);
struct SampleMass {double left{},right{};};
struct SampleSlope {const double* left{};const double* right{};};
SampleMass sample_mass(const GasTraces&,int axis,int side,GasWave,PortMaterial,const GasFlux&);

struct CutSection {
  double y,z;
  double fraction() const { return y*z; }
  double area(int d) const { return d==0?fraction():d==1?z:y; }
};

struct CutPlate {
  int first{},last{},plane{},offset{};
  double lower[2]{},upper[2]{};
  bool full[2]{};
  void define(const GasMeshPlan&,int,const ax::Geometry&);
  CutSection section(const ax::IntVect&) const;
  double open(const ax::IntVect&,int) const;
  Real3 centre(const ax::IntVect&,const MeshBlock&) const;
  bool regular(const ax::IntVect&,int) const;
};
#endif

#ifndef AMREX_USE_GPU
// Leaf-only pressure storage. The face bundle is independent of the
// physical flux buffer, which must survive the last pressure correction.
struct LevelProjection {
  enum Cell { pressure, rho, sound, velocity, eos=velocity+3, temperature, gamma,
              acceleration, direction=acceleration+3, count };
  enum Row { storage, rhs, increment, residual, image, trial_sound, entries };
  enum Face { traction, speed, tau, slots };
  ax::MultiFab field,rows,parents,first,base,face[3];
  ax::MultiFab previous[3]; // nested projection only, never part of a checkpoint
  void define(const ax::BoxArray&,const ax::DistributionMapping&,int);
};
#endif

struct GasLevel {
  ax::MultiFab state,work[2],flux[3],reacted;
  bool after_reaction{};
  ax::iMultiFab bad;
#ifndef AMREX_USE_GPU
  LevelProjection projection;
  CutPlate plate;
  ax::MultiFab force,partial,expansion,thermal;
  ax::MultiFab mixing; // PaSR only: beginning and post-transport dynamic SGS viscosity.
  ax::iMultiFab support;
  ax::MultiFab parents,test,products,coefficient;
#endif
#ifdef AMREX_USE_GPU
  ax::MultiFab primitive,workspace;
#endif
  std::array<std::unique_ptr<ax::iMultiFab>,3> owner;
  ax::MultiFab& stage(unsigned s) { return s?work[(s-1)%2]:(after_reaction?reacted:state); }
  void define(const ax::BoxArray&,const ax::DistributionMapping&,const ax::Geometry&,int,int,int);
};

// Per-accepted-step diagnostics. Integrate rates only after a successful
// stage, and report level-local resolved kinetic fluctuations on leaf cells.
struct LevelTransport {
  double volume{},mass{},momentum[3]{},energy{},sample{},area{},heat{},work{};
  double eddy{},defect{},enthalpy{},diffusivity{},acoustic{},advection_diffusion{};
  void add(const LevelTransport&,double);
};

class GasHierarchy final : public ax::AmrCore {
 public:
  explicit GasHierarchy(GasRun&);
  Status start();
  Status restore(const std::filesystem::path& path,ApplicationRunReport& report);
  Status checkpoint(const std::filesystem::path& path,ApplicationRunReport& report) const;
  Status advance(double,std::uint64_t);
  Status write(const ApplicationRunOptions&,ApplicationRunReport&,bool,bool,bool,bool);
  std::vector<double> inventory(unsigned stage=0);

  // nvcc requires the enclosing functions of extended device lambdas to
  // be accessible. This adapter is private to the implementation.
  bool indicators(ax::MultiFab& features,ax::MultiFab& restricted);
  void MakeNewLevelFromCoarse(int,double,const ax::BoxArray&,const ax::DistributionMapping&) override;
  double rate(int,unsigned);
  bool faces(int,unsigned,bool,GasStage);
  bool update(int,unsigned,GasStage,bool&);
  void integrate(int,GasStage);
#ifdef AMREX_USE_GPU
  void prepare_faces(int l,unsigned s,int ghosts);
#else
  bool prepare_thermal();
  bool prepare_wall_zones();
  Status probe_layout(GasProbes&) const;
  Status read_probes(GasProbes&) const;
  bool solid(int lev,ax::IntVect i) const noexcept;
  bool protect_wall(const ax::IntVect&) const noexcept;
  const GasPort& external_port(int lev,unsigned side,ax::IntVect cell) const;
#endif

 private:
  GasRun& run;
  GasCase& input;
  const int width,halo,columns;
  std::array<GasLevel,2> levels;
  bool face_pressure{};
  ax::iMultiFab leaf;
  std::unique_ptr<ax::FluxRegister> correction;
  // Local cost of one attempted window ending in an accepted step.
  // Profile rows are never fed back into the timestep or checkpoint.
  struct BatchCost {
    double seconds{};
    std::uint64_t cells{},active{},rhs{};
  };
  struct LevelCost {
    std::array<BatchCost,2> chemistry{};
    double wave{},diffusion{},peak{};
  };
  struct StepCost {
    std::array<LevelCost,2> level{};
    int count{};
    double cap{},candidate{},elapsed{},transport{},mixing{},retry{};
    bool regrid_limit{};
    const char* pressure_bound{"cfl"};
    double chemistry[2]{},waiting[2]{};
    double assign{},scatter{},gather{};
    std::uint64_t remote{};
    double exchange{},flux{},sync{},reduce{},regrid{};
  } profile;
  enum class CostColumns { unknown,basic,transfers };
  CostColumns cost_columns{CostColumns::unknown};
  std::string cost_row(std::uint64_t step,double time,double output,bool header) const;
  double sync_seconds{};
  std::vector<double> before_sync, after_sync;
  std::vector<GasConserved> reactors;
  std::vector<double> composition;
  bool chemistry(double dt,bool first,double time);
#ifndef AMREX_USE_GPU
  // This layout belongs only to the CV batches. The grid, random fields
  // and checkpoint always keep their original owners.
  ax::BoxArray prior_tiles;
  ax::Vector<int> prior_executors;
  ax::Vector<ax::Long> chemistry_cost;
  void remap_reactors();
  ax::Vector<double> batch_work;
  std::unique_ptr<ax::MultiFab> distributed;
  void map_reactors(const ax::Vector<int>&);
  void assign_reactors(bool changed);
  void copy_reactors(ax::MultiFab&,const ax::MultiFab&,bool gather,int half);
  std::vector<double> reaction_volume,reaction_eddy;
  void record_eddy(int lev,const ax::MFIter&,const MeshBlock&,int half);
  bool refresh_eddy(unsigned stage,double time);
#endif
#ifdef AMREX_USE_GPU
  GasCaloric caloric{};
  ax::Gpu::DeviceVector<GasCaloric::Polynomial> table;
  ax::Gpu::DeviceVector<double> switches,inflow,duct_faces;
  mutable std::uint64_t host_to_device{},device_to_host{},control_bytes{};
  void bind_device();
  void device_stats() const;
#endif
  int sample_begin() const {return input.amr.sample_begin(width);}
  // The remap fluxes occupy the moment slot on a single-closure run.
  // When samples are present they have their own contiguous face slots.
  int remap_begin() const {return input.amr.pdf.fields?columns:width;}
  bool stage_fluxes() const noexcept {
    return input.amr.pressure || input.amr.kapila || input.amr.thermal_moment || input.grid.reaction ||
           face_pressure;
  }
  Status geometry_layout(ax::BoxArray& fine,bool initial=true) const;
  void interfaces();
  bool synchronize();
  void accumulate(int lev,GasStage clock);
  bool average(unsigned stage,bool final_samples=false);
  double ceiling(unsigned stage,double time=0.);
#ifndef AMREX_USE_GPU
  double periodic_rate(int axis) const;
  struct HeatRange {
    double lower=-std::numeric_limits<double>::infinity();
    double upper=std::numeric_limits<double>::infinity();
    bool flat{};
  };
  MaterialBounds bounds;
  bool multi_material{};
  std::vector<MaterialCell> material;
  std::vector<double> balance_mass;
  bool material_state(const GasFace&,double,MaterialCell&) const;
  bool material_trace(const MeshBlock&,const ax::IntVect&,int,int,GasFace&,Span<double>,HeatRange&);
  bool thermal_flux(const MeshBlock&,const ax::Array4<const double>&,
                    const ax::Array4<double>&,const ax::IntVect&,int,int,bool,
                    FaceWeights,PortMaterial,const GasTraces&,const HeatRange*,GasFlux&,
                    const GasFace* adjacent=nullptr);
  bool thermal_difference(double,Span<double>,double,double,double&,Span<const double> shift={}) const;
  bool restrict_thermal(unsigned,bool final_samples);
  std::vector<StreamState> streams;
  bool pressure_transport(double,int,double&);
  bool pressure_state(bool initial,double h,double impulse_dt,bool predict);
  void store_faces(int);
  bool correct_faces(double dt,double diffusion);
  enum class PressurePass { estimate, endpoint, first, repeat, product };
  bool static_planes(unsigned);
  bool opening_bound(double&,double&,PressurePass);
  bool pressure_endpoint(double,double,const char* source="chemistry");
  bool pressure_opening(int,const ax::MFIter&,int,int,ax::IntVect,double,PressurePass);
  bool pressure_faces(double,PressurePass);
  bool pressure_solve(double);
  void pressure_guess(double);
  bool pressure_trial(unsigned,double,double);
  void pressure_halo(int,int);
  double pressure_action(double,bool verify);
  void pressure_base(unsigned,double);
  void match_fluxes();
  // True wave and residual transport remain separate at every stage.
  // Trace-only leaf rates from the last physical evaluation of each stage.
  std::array<double,4> opening_samples{};
  std::array<double,2> opening_energy{};
  double pressure_cfl{},pressure_rates[4]{},opening_wave{},opening_gap{};
  double fan_weight{};
  ax::Long fan_counts[5]{};
  bool coupled_stage(unsigned,GasStage);
  void stream_totals(const ax::Array4<double>&,const ax::IntVect&) const;
  bool stream_state(const ax::Array4<const double>&,const ax::IntVect&,
                    Span<double>,GasFace&,StreamState&) const;
  bool stream_flux(const MeshBlock&,const ax::IntVect&,int,GasWave,
                   const ax::Array4<double>&,GasFlux&);
  std::string stream_rows(std::uint64_t,double) const;
  std::array<double,4> plate_change{};
  bool wall_load(int,const ax::MFIter&,const MeshBlock&);
  void plate_integral(int,GasStage);
  std::string plate_rows(std::uint64_t,double) const;
  void restrict_cut(unsigned);
  enum class Pool {initial,feed,escaped,wall,gas};
  struct Location { int level{},box{},owner{-1}; ax::IntVect cell{}; };
  struct DropState {
    std::vector<GasDrop> parcels;
    std::vector<spray::detail::InjectorCommittedState> counters;
    std::array<DropBalance,5> log{};
    portable::BreakupEnergyLedger conversion{}; // accepted step only
    std::uint64_t processed{},split{},terminal{},injected{},departed{},migrated{};
    DropBalance& operator[](Pool key) {return log[int(key)];}
  };
  DropState spray,flight;
  std::vector<double> pure_vapor;
  Location locate(const std::array<double,3>& point,bool include_upper) const;
  Location locate(const GasDrop& p) const {return locate(p.state.position_m,false);}
  bool relocate(DropState&);
  bool spray_start();
  bool spray_trial(double dt,std::uint64_t step);
  bool spray_interval(double,std::uint64_t,const DropState&,DropResult&);
  bool land(GasDrop,bool tracked);
  bool spray_read(const std::filesystem::path&,int,std::uint64_t,double);
  void observe_spray(spray::Observer&) const;
  std::string spray_archive(std::uint64_t step,double time) const;
  void spray_report(std::vector<double>&,std::string&,std::string&,
                    const std::vector<double>& sums,std::uint64_t,double) const;
  PdfWork pdf;
  std::vector<double> opposite;  // second active material on a blended wave face
  bool pdf_draw(std::uint64_t index);
  bool pdf_filter();
  void pdf_ghosts(ax::MultiFab GasLevel::* member);
  bool pdf_mix(const ax::Array4<double>&,const ax::IntVect&,double,double,double,double,double,double);
  bool pdf_moment(const ax::Array4<double>&,const ax::IntVect&,double);
  bool pdf_seed(const ax::Array4<double>&,const ax::IntVect&,double);
  bool pdf_reserves();
  bool pdf_valid() const;
  bool pdf_realize();
  bool pdf_finish(double dt);
  void pdf_state(const ax::Array4<double>&,const ax::IntVect&);
  bool pdf_trace(const ax::Array4<const double>&,const ax::IntVect&,const GasFace&,double*,const double*&);
  void pdf_offset(const ax::Array4<const double>&,const ax::Array4<const double>&,
                  const ax::IntVect&,const ax::IntVect&);
  void pdf_stencil();
  void pdf_flux(const ax::Array4<const double>&,const ax::Array4<double>&,
                const ax::IntVect&,unsigned,SampleMass,double,SampleSlope,int) const;
  double pdf_variance(const ax::Array4<const double>&,const ax::IntVect&) const;
  bool pdf_project(const ax::Array4<double>&,const ax::IntVect&,double,
                   const ax::Array4<const double>* transported=nullptr);
  bool pdf_relax(int,const ax::MFIter&,const MeshBlock&,double);
  std::array<double,10> pdf_totals() const;
  bool pdf_remap(const std::array<double,10>&,const std::array<double,10>&,
                 std::uint64_t,double);
  std::string pdf_rows(std::uint64_t,double,std::string&) const;
  WallMap wall_map; // global directed parent faces, independent of regridding
  void bind_wall_zones(int lev,const ax::Box&,const MeshBlock&);
  std::vector<std::uint16_t> labels;
  std::array<bool,6> perforated{};
  std::array<std::vector<GasPort>,6> section_ports;
  bool local_ports(int lev,const ax::Box& region,GasGrid&);
  bool orient_port(int lev,unsigned side,ax::IntVect i,GasPort& port) const;
  std::vector<double> torque;
  void angular_rate(int lev,unsigned side,ax::IntVect i,std::size_t patch,Real3 inward);
  void report_swirl(std::uint64_t index);
  void wall_balance(int lev,GasStage);
  void surface(unsigned group,int side,double area_time,const ax::Array4<const double>&,
               const ax::IntVect&,bool wall);
  bool decode(int lev,unsigned stage,const ax::MFIter&,MeshBlock&,GasGrid&,bool cached=false);
  void prolong(unsigned stage);
  double block_rate(int,const ax::MFIter&,const MeshBlock&,const GasGrid&);
  double transport_rate(int lev,unsigned stage);
  void record_transport(int lev,const ax::MFIter&,const MeshBlock&,const GasGrid&);
  std::string transport_rows(std::uint64_t step,double time) const;
  LevelTransport trial[2]{},transport[2]{},limits[2]{};
  struct Stencil {
    ax::Long smooth{},selected{},physical{},coarse{},compression{},material{},
             outflow{},invalid{},replay{},integrated{};
    void add(const Stencil&) noexcept;
  };
  Stencil counts[2]{},pass_counts[2]{};
  std::vector<std::uint16_t> missing;
  std::vector<double> stencil,quadrature,line;
  bool integrate_stencil(int lev,const ax::MFIter&,const MeshBlock&,GasGrid,unsigned);
  bool high_flux(int lev,const MeshBlock&,const ax::IntVect&,unsigned,bool,GasFlux&);
  std::string stencil_rows(std::uint64_t,double) const;
#endif
  std::vector<GasFace> traces;
  std::vector<std::size_t> gradient_cells;
  std::vector<double> fractions,scratch;
  std::uint64_t attempts{}, replays{};
  std::uint64_t revision{};
  RegridClock tags;
  std::vector<unsigned> retention;
  double regrid_seconds{},collective_seconds{},max_reduce_seconds{},peak_batch_seconds{};
  double leaf_steps{},cell_steps{};
  void reduction(double started);
  std::string changes;
  Status initial_regions(ax::BoxArray& fine) const;
  Status adapt(std::uint64_t step,double time,bool check);
  ax::MultiFab previous;
  void allocate(GasLevel&,int,const ax::BoxArray&,const ax::DistributionMapping&);
  double communication{}, flux_seconds{}, advance_seconds{}, io_seconds{};
  void MakeNewLevelFromScratch(int,double,const ax::BoxArray&,const ax::DistributionMapping&) override;
  void RemakeLevel(int,double,const ax::BoxArray&,const ax::DistributionMapping&) override;
  void ClearLevel(int lev) override;
  void ErrorEst(int,ax::TagBoxArray&,double,int) override {}
  void fill(int,unsigned,double);
  Status plot(const std::filesystem::path&,const ApplicationRunReport&);
};

}  // namespace hundun::detail
