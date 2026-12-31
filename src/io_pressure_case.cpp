// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"

#include <algorithm>
#include <stdexcept>

namespace hundun::detail::combustor {
namespace {
constexpr const char* faces[]{"x_min","x_max","y_min","y_max","z_min","z_max"};

void thermo_table(const Setup& s,const Path& path) {
  auto out=file(path);
  // Keep one authoritative mechanism. The native compiler also needs
  // the two source cp/R values at each NASA switch, including after MPI.
  out<<"HUNDUN_GAS_MATERIAL_V1\nclosure "<<s.closure
     <<"\ntransport "<<s.gas.transport;
  if(!s.gas.fixed_schmidt()) out<<"\nspecies_diffusion "<<s.gas.diffusion_name();
  if(!s.gas.reacting())
    out<<"\ngas mechanism.yaml "<<quote(s.phase)<<' '<<s.digest;
  out<<"\nend\n";
  out.close();
}

void port(std::ostream& out,const Setup& s,unsigned i,const Face& f,bool local=false) {
  const auto& q=f.state;
  const bool inlet=f.kind==Port::inlet;
  const bool outlet=f.kind==Port::pressure_outlet;
  const auto* kind=q.supply?"mass_flow_inlet":inlet?"velocity_inlet":outlet?"pressure_outlet":
      f.kind==Port::no_slip?"no_slip_wall":f.kind==Port::slip?"symmetry":"periodic";
  const auto* thermal=f.wall_temperature?"isothermal_wall":
      f.kind==Port::no_slip?"adiabatic_wall":"none";
  Real3 direction{};
  const double sign=i%2?-1.:1.;
  if(i<2) direction.x=sign;
  else if(i<4) direction.y=sign;
  else direction.z=sign;
  out<<R"({"flow_kind":)"<<quote(kind)<<R"(,"thermal_kind":)"
     <<quote(thermal)<<R"(,"velocity":)";
  triple(out,inlet?q.velocity:Real3{});
  out<<R"(,"direction":)";
  triple(out,q.supply?q.supply->direction:direction);
  out<<R"(,"backflow_velocity":)";
  triple(out,outlet?q.velocity:Real3{});
  out<<R"(,"mass_flow_rate":)"<<(q.supply?q.supply->rate_kg_s:0.)
     <<R"(,"pressure":)"<<(outlet || local?q.pressure:0.)
     <<R"(,"temperature":)"<<(inlet?q.temperature:f.wall_temperature.value_or(0.))
     <<R"(,"total_pressure":0,"total_temperature":0,"backflow_temperature":)"
     <<(outlet?q.temperature:0.)
     <<R"(,"heat_flux":0,"relaxation":0,"mach_limit":0.95,"allow_backflow":)"
     <<(outlet?"true":"false")<<R"(,"scalars":[)";
  if(f.kind!=Port::periodic) for(std::size_t j=0;j+1<s.names.size();++j) {
    const double value=inlet || outlet?s.streams.at(q.stream).mass[j]:0.;
    out<<(j?",":"")<<R"({"stable_name":)"<<quote(s.names[j])
       <<R"(,"kind":)"<<quote(inlet?"dirichlet":"zero_gradient")
       <<R"(,"value":)"<<(inlet?value:0.)
       <<R"(,"backflow_kind":)"<<quote(outlet?"dirichlet":"zero_gradient")
       <<R"(,"backflow_value":)"<<(outlet?value:0.)<<'}';
  }
  out<<"]}";
}

void reaction(std::ostream& out,const Setup& s) {
  out<<R"("reaction":{"model":)"<<quote(s.gas.reactor_name())
     <<R"(,"representation":"direct_cantera",
"mechanism_file":"mechanism.yaml","mechanism_sha256":)"<<quote(s.digest)
     <<R"(,"phase":)"<<quote(s.phase);
  if(s.min_explicit) out<<R"(,"temperature_min_k":)"<<s.reaction_range.minimum_k;
  if(s.max_explicit) out<<R"(,"temperature_max_k":)"<<s.reaction_range.maximum_k;
  out<<R"(,"chemistry_solver":)";
  chemistry_controls(out,s.gas.integration);
  bool first=true;
  for(const auto& inlet:s.fuels.inlets) {
    const auto& stream=s.streams.at(inlet.stream);
    out<<(first?R"(,"fuels":[)":",")<<R"({"basis":"mass")";
    if(inlet.patch) out<<R"(,"patch":)"<<inlet.patch;
    else out<<R"(,"face":)"<<quote(faces[inlet.face]);
    out<<R"(,"minimum_kmol_per_kg":0,"combustibles":[)";
    first=false;
    for(std::size_t k=0;k<stream.combustibles.size();++k)
      out<<(k?",":"")<<quote(stream.combustibles[k]);
    out<<R"(],"composition":)";
    fractions(out,s,stream);
    out<<'}';
  }
  if(s.fuels.separate_vapor) {
    // Declaration only. The accepted droplet exchange supplies all vapor.
    const auto vapor=quote(s.spray->vapor);
    out<<(first?R"(,"fuels":[)":",")
       <<R"({"basis":"mass","minimum_kmol_per_kg":0,"combustibles":[)"<<vapor
       <<R"(],"composition":{)"<<vapor<<":1}}";
    first=false;
  }
  if(!first) out<<']';
  out<<'}';
}

}  // namespace

void write_pressure(const Setup& s,const Path& staging) {
  if(std::none_of(s.faces.begin(),s.faces.end(),
       [](const Face& f){return f.kind==Port::pressure_outlet;}))
    throw std::invalid_argument("pressure route requires an open pressure reference");
  // Gas flux and particle contact share the same aperture footprint.
  for (const auto& patch : s.patches) {
    if(patch.immersed) continue;
    const auto& parent=s.faces[patch.face];
    if (parent.kind!=Port::no_slip) continue;
    if (parent.wall_temperature || parent.state.supply || !patch.state.supply)
      throw std::invalid_argument("pressure wall openings require an adiabatic wall and metered gas");
  }
  thermo_table(s,staging/"thermophysics.d");
  auto out=file(staging/"case.json");
  const auto& l=s.length;
  const auto& o=s.origin;
  out<<R"({"schema_version":1,"units":"SI","mesh":{"kind":)";
  if(s.axes_digest.empty()) out<<R"("uniform")";
  else out<<R"("runtime_axes_v1","axes_file":"axes.dat")";
  out<<R"(,"domain":{"lower":)";
  triple(out,o);
  out<<R"(,"upper":)";
  triple(out,Real3{o.x+l.x,o.y+l.y,o.z+l.z});
  out<<R"(},"exact_cells":)";
  triple(out,s.cells);
  out<<R"(,"base_spacing":)";
  if(s.axes_digest.empty()) out<<"null";
  else triple(out,s.max_spacing);
  out<<R"(,"minimum_spacing":)";
  triple(out,s.min_spacing);
  out<<R"(,"max_growth_ratio":)"<<s.max_growth<<R"(,"focus_regions":[],"data_files":[],"immersed_boundary":)";
  if(s.marker_digest.empty()) out<<"null";
  else {
    out<<R"({"fluid_side":"outside","geometry_mode":"imported_cartesian_marker",)"
       <<R"("marker_file":"fluid.d","reconstruction_policy":"adaptive_order","wall_pressure":"face_neumann")";
    if(!s.internal_walls.empty()) out<<R"(,"wall_zones":"walls.d")";
    out<<'}';
  }
  out<<R"(,"limits":{"max_global_cells":4294967296,"max_memory_bytes_per_rank":17179869184}},
"flow":{"model":"single_phase_low_mach_compressible","pressure_reference":"boundary_absolute","reacting":)"<<(s.gas.reacting()?"true":"false")<<R"(},
"solver":{"coupling":"CN_BE","pressure_correctors":2},
"thermophysics":{"data_file":"thermophysics.d"},"turbulence":)";
  turbulence(out,s,false);
  out<<R"(,
"schemes":{"momentum":"limited_central2","enthalpy":"limited_central2","species":"tvd2",
"passive_scalar":"tvd2","diffusion":"central2","limiter":1.0},
"time":{"control":"adaptive_flow","scheme":"cn_be","initial_dt":)"<<s.max_dt
     <<R"(,"minimum_dt":)"<<s.max_dt/256.<<R"(,"maximum_dt":)"<<s.max_dt
     <<R"(,"convective_cfl":0.8,"viscous_cfl":0.5,"thermal_cfl":0.5,"species_cfl":0.5,
"acoustic_cfl":0.8,"maximum_growth":1.25,"retry_factor":0.5,"maximum_retries":8,
"minimum_bdf_ratio":0.2,"maximum_bdf_ratio":5},"transported_scalars":[)";
  // A positive matrix coefficient is still required by the implicit
  // iteration. It is not a physical Sc in the mixture-averaged law.
  const double sc=s.gas.fixed_schmidt()?s.gas.molecular_schmidt:1.;
  for(std::size_t k=0;k+1<s.names.size();++k) {
    out<<(k?",":"")<<R"({"stable_name":)"<<quote(s.names[k])
       <<R"(,"role":"species","molecular_schmidt":)"<<sc
       <<R"(,"turbulent_schmidt":)"<<s.gas.turbulence.turbulent_schmidt<<'}';
  }
  out<<R"(],"boundaries":{)";
  for(unsigned i=0;i<s.faces.size();++i) {
    out<<(i?",\n":"\n");
    out<<quote(faces[i])<<':';
    port(out,s,i,s.faces[i]);
  }
  out<<'}';
  if(!s.patches.empty()) {
    out<<",\n";
    out<<R"("patch_inlets":{)";
    if(!s.internal_inlets.empty()) out<<R"("faces_file":"inlets.d",)";
    out<<R"("patches":[)";
    for(std::size_t k=0;k<s.patches.size();++k) {
      const auto& patch=s.patches[k];
      const auto& b=patch.window;
      out<<(k?",":"")<<R"({"label":)"<<k+1<<R"(,"face":)"<<quote(faces[patch.face]);
      if(patch.immersed) out<<R"(,"immersed":true)";
      else if(!patch.rows.empty()) inlet_rows(out,patch.rows);
      else out<<R"(,"window":[)"<<b[0]<<','<<b[1]<<','<<b[2]<<','<<b[3]<<']';
      out<<R"(,"boundary":)";
      port(out,s,patch.face,{Port::inlet,patch.state},true);
      inlet_profile(out,patch.state);
      out<<'}';
    }
    out<<"]}";
  }
  if(s.gas.reacting()) {
    out<<",\n";
    reaction(out,s);
  }
  if(s.spray) write_spray_input(out,s);
  out<<"}\n";
  out.close();
}

}  // namespace hundun::detail::combustor
