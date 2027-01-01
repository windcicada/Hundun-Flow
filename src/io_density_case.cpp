// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"

namespace hundun::detail::combustor {
namespace {
void state(std::ostream& out,const Setup& s,const State& q) {
  out<<R"({"pressure_pa":)"<<q.pressure<<R"(,"temperature_k":)"<<q.temperature
     <<R"(,"velocity_m_s":)";
  triple(out,q.velocity);
  out<<R"(,"mass_fractions":)";
  fractions(out,s,s.streams.at(q.stream));
  out<<'}';
}

void blocks(std::ostream& out,const Setup& s) {
  const auto& files=s.blocks->files;
  if(s.blocks->linear) out<<R"(,"reconstruction":"linear")";
  if(s.blocks->time!=PressureTime::projected)
    out<<R"(,"time_integrator":")"<<pressure_time(s.blocks->time)<<'"';
  if(s.blocks->segmented) out<<R"(,"imex_table":"segmented")";
  const auto& t=s.blocks->tolerances;
  if(!t.defaults())
    out<<R"(,"pressure_tolerances":{"nonlinear_tolerance":)"<<t.nonlinear
       <<R"(,"linear_relative_tolerance":)"<<t.relative
       <<R"(,"linear_absolute_tolerance":)"<<t.absolute
       <<R"(,"linear_policy":")"<<(t.inexact?"inexact":"fixed")<<R"("})";
  if(s.blocks->hybrid) out<<R"(,"pressure_flux":"hybrid")";
  if(s.blocks->nested) out<<R"(,"pressure_coupling":)"<<quote(s.blocks->receiver?"receiver":"nested");
  if(s.blocks->passive_opening_step) out<<R"(,"local_opening_step":"passive")";
  else if(s.blocks->local_opening_step) out<<R"(,"local_opening_step":true)";
  if(s.blocks->acoustic_wall) out<<R"(,"wall_trace":"acoustic")";
  if(s.blocks->frequency_hz>0.)
    out<<R"(,"resolve_frequency_hz":)"<<s.blocks->frequency_hz;
  out<<R"(,"blocks":{"decomp":)"<<quote(files.decomp.generic_string())
     <<R"(,"config":)"<<quote(files.config)<<R"(,"vertices":[)";
  for(std::size_t i=0;i<files.vertices.size();++i)
    out<<(i?",":"")<<quote(files.vertices[i]);
  out<<']';
  if(!files.surface.empty())
    out<<R"(,"stl_z_mm":)"<<quote(files.surface.generic_string())<<R"(,"stl":)"<<quote(files.stl);
  else if(!files.masks.empty()) {
    out<<R"(,"cell_masks":)"<<quote(files.masks.generic_string())<<R"(,"fluid":[)";
    for(std::size_t i=0;i<files.fluid.size();++i)
      out<<(i?",":"")<<quote(files.fluid[i]);
    out<<']';
    if(!files.internal.empty()) {
      out<<R"(,"internal_faces":)"<<quote(files.internal.generic_string())<<R"(,"markers":[)";
      for(std::size_t i=0;i<files.markers.size();++i)
        out<<(i?",":"")<<quote(files.markers[i]);
      out<<']';
    }
  } else out<<R"(,"all_fluid":true)";
  out<<R"(},"initial":)";
  if(s.profile) {
    const auto& p=*s.profile;
    out<<R"({"background":)";
    state(out,s,s.initial);
    out<<R"(,"profile":{"center_m":)";
    triple(out,p.center);
    out<<R"(,"axis":)";
    triple(out,p.axis);
    out<<R"(,"radius_m":)"<<p.radius<<R"(,"width_m":)"<<p.width
       <<R"(,"temperature_k":)"<<p.temperature<<R"(,"phi":)"<<p.phi
       <<R"(,"stoich_ratio":)"<<p.stoich_ratio<<R"(,"mass_fractions":)";
    fractions(out,s,s.streams.at(p.feed));
    out<<"}}";
  } else if(!files.initial.species.empty()) {
    const auto& values=files.initial;
    out<<R"({"background":)";
    state(out,s,s.initial);
    out<<R"(,"cell_data":{"species":[)";
    for(std::size_t i=0;i<values.species.size();++i) out<<(i?",":"")<<quote(values.species[i]);
    out<<R"(],"check_conserved":)"<<(values.check_conserved?"true":"false")<<R"(,"sha256":[)";
    for(std::size_t i=0;i<values.sha256.size();++i) out<<(i?",":"")<<quote(values.sha256[i]);
    out<<"]}}";
  } else if(s.blocks->physical) {
    const auto& source=*s.blocks->physical;
    out<<R"({"background":)";
    state(out,s,s.initial);
    out<<R"(,"physical":{"file":)"<<quote(source.file.generic_string())
       <<R"(,"sha256":)"<<quote(source.sha256)<<"}}";
  } else if(s.blocks->seed) {
    const auto& source=*s.blocks->seed;
    out<<R"({"background":)";
    state(out,s,s.initial);
    out<<R"(,"field":{"case":)"<<quote(source.root.generic_string())
       <<R"(,"checkpoint":)"<<quote(source.checkpoint.generic_string())
       <<R"(,"inputs":)"<<quote(source.inputs)<<R"(,"manifest":)"<<quote(source.manifest)
       <<R"(,"roundoff":)"<<quote(source.roundoff)<<"}}";
  } else state(out,s,s.initial);
  out<<R"(,"boundaries":{)";
  s.blocks->walls.write(out);
  out<<R"(,"zones":[)";
  bool first=true;
  for(const auto& z:s.blocks->zones) {
    out<<(first?"":",")<<R"({"name":)"<<quote(z.name)<<R"(,"markers":[)";
    for(std::size_t j=0;j<z.markers.size();++j) out<<(j?",":"")<<z.markers[j];
    out<<R"(],"layers":)"<<z.layers<<R"(,"type":)";
    if(z.state.supply) {
      out<<R"("mass_flux_inlet","mass_flow_rate_kg_per_s":)"<<z.state.supply->rate_kg_s
         <<R"(,"direction":)";
      if(z.state.supply->rotation) axis_swirl(out,*z.state.supply->rotation);
      else if(z.normal) out<<R"("normal")";
      else triple(out,z.state.supply->direction);
    } else out<<quote(z.kind==Port::inlet?"characteristic":"pressure_outlet");
    if(z.response!=OutletResponse::native) out<<R"(,"response":)"<<quote(outlet_response(z.response));
    out<<R"(,"state":)";
    state(out,s,z.state);
    out<<'}';
    first=false;
  }
  out<<"]}}\n";
}

void inlet(std::ostream& out,const Setup& s,const State& q) {
  if(q.supply) {
    out<<R"("mass_flux_inlet","mass_flux_kg_m2_s":)"<<q.supply->flux_kg_m2_s
       <<R"(,"direction":)";
    triple(out,q.supply->direction);
  } else out<<R"("characteristic")";
  out<<R"(,"state":)";
  state(out,s,q);
}
}  // namespace

void write_density(const Setup& s,const Path& staging) {
  auto out=file(staging/"supersonic.json");
  // TENO splits characteristic fluxes using the physical acoustic speed.
  // Preserve the exact native MUSCL deck, including its restart identity.
  if(s.layer_pressure) {
    out<<R"({"solver":"pressure","units":"SI","scheme":"muscl","time_integrator":"gkc","cfl":0.42)";
    if(s.layer_nested) out<<R"(,"pressure_coupling":"nested")";
    if(s.layer_hybrid) out<<R"(,"pressure_flux":"hybrid")";
    if(s.layer_frequency_hz>0.) out<<R"(,"resolve_frequency_hz":)"<<s.layer_frequency_hz;
  } else if(s.block_pressure())
    out<<R"({"solver":"pressure","units":"SI","scheme":"pressure_correction","cfl":0.42)";
  else
    out<<R"({"solver":)"<<quote(s.teno()?"supersonic":"all_speed")
       <<R"(,"units":"SI","scheme":)"<<quote(s.density_scheme)<<R"(,"cfl":0.42)";
  if(!s.sampling.empty()) out<<R"(,"sampling":)"<<s.sampling;
  if(!s.blocks || s.gas.transport!="inviscid") {
    out<<R"(,
"transport":{"model":)"<<quote(s.gas.transport);
    if(s.gas.fixed_schmidt()) out<<R"(,"schmidt":)"<<s.gas.molecular_schmidt;
    out<<'}';
  }
  out<<R"(,"chemistry":{"model":)"<<quote(s.gas.reactor_name());
  if(s.gas.striped) out<<R"(,"distribution":"striped")";
  if(s.gas.progress) out<<R"(,"integrator":")"<<integrator_name(s.gas.progress)<<'"';
  if(s.gas.mixing_c_z) out<<R"(,"c_z":)"<<*s.gas.mixing_c_z;
  if(s.gas.max_mixing_step_s) out<<R"(,"max_mixing_step_s":)"<<s.gas.max_mixing_step_s;
  if(s.gas.reacting()) {
    // Omitted endpoints remain omitted so a pre-range deck can still
    // resume with the original physical convention stored in its archive.
    if(s.min_explicit) out<<R"(,"temperature_min_k":)"<<s.reaction_range.minimum_k;
    if(s.max_explicit) out<<R"(,"temperature_max_k":)"<<s.reaction_range.maximum_k;
    // The native restart identity includes the deck bytes. Keep the
    // historical encoding when all three controls equal native defaults.
    if(!s.gas.integration.defaults())
      out<<R"(,"rtol":)"<<s.gas.integration.relative<<R"(,"atol":)"<<s.gas.integration.absolute
         <<R"(,"max_steps":)"<<s.gas.integration.steps;
  }
  out<<'}';
  out<<R"(,
"mechanism":{"file":"mechanism.yaml","phase":)"<<quote(s.phase)
     <<R"(},"closure":)"<<quote(s.closure);
  if(s.blocks) {
    if(s.gas.turbulence.kind!=TurbulenceKind::none) {
      out<<R"(,"turbulence":)";
      turbulence(out,s,true);
    }
    if(s.spray) write_spray_input(out,s);
    if(!s.pdf.empty()) out<<R"(,"pdf":)"<<s.pdf;
    blocks(out,s);
    out.close();
    return;
  }
  out<<R"(,"cells":)";
  triple(out,s.cells);
  out<<R"(,"length_m":)";
  triple(out,s.length);
  out<<R"(,"origin_m":)";
  triple(out,s.origin);
  if(s.gas.turbulence.kind!=TurbulenceKind::none) {
    out<<R"(,"turbulence":)";
    turbulence(out,s,true);
  }
  if(!s.axes_digest.empty()) out<<R"(,"axes_file":"axes.dat")";
  if(!s.marker_digest.empty()) out<<R"(,"fluid_marker":"fluid.d")";
  if(!s.internal_walls.empty()) out<<R"(,"wall_zones":"walls.d")";
  out<<R"(,"initial":)";
  state(out,s,s.initial);
  if(!s.regions.empty()) {
    out<<R"(,"regions":[)";
    for(const auto& r:s.regions) {
      if(&r!=s.regions.data()) out<<',';
      out<<R"({"lo_m":)";
      triple(out,r.lo_m);
      out<<R"(,"hi_m":)";
      triple(out,r.hi_m);
      out<<R"(,"state":)";
      state(out,s,r.state);
      out<<'}';
    }
    out<<']';
  }
  out<<R"(,"boundaries":{)";
  for(unsigned i=0;i<s.faces.size();++i) {
    const auto& face=s.faces[i];
    out<<(i?",\n":"\n")<<quote(sides[i])<<R"(:{"type":)";
    switch(face.kind) {
      case Port::inlet:
        inlet(out,s,face.state);
        break;
      case Port::pressure_outlet:
        out<<R"("pressure_outlet","pressure_pa":)"<<face.state.pressure<<R"(,"state":)";
        state(out,s,face.state);
        if(face.isentropic) out<<R"(,"response":"isentropic")";
        break;
      case Port::slip: out<<R"("slip")"; break;
      case Port::no_slip:
        out<<R"("no_slip")";
        if(face.wall_temperature) out<<R"(,"temperature_k":)"<<*face.wall_temperature;
        break;
      case Port::periodic: out<<R"("periodic")"; break;
    }
    out<<'}';
  }
  out<<'}';
  if(!s.internal_inlets.empty()) out<<R"(,"inlet_faces":"inlets.d")";
  if(!s.patches.empty()) {
    out<<R"(,"patches":[)";
    for(std::size_t i=0;i<s.patches.size();++i) {
      const auto& p=s.patches[i];
      out<<(i?",":"")<<R"({"side":)"<<quote(sides[p.face]);
      if(p.immersed) out<<R"(,"immersed":true)";
      else if(!p.rows.empty()) inlet_rows(out,p.rows);
      else out<<R"(,"lo_m":[)"<<p.lower[0]<<','<<p.lower[1]
              <<R"(],"hi_m":[)"<<p.upper[0]<<','<<p.upper[1]<<']';
      out<<R"(,"condition":{"type":)";
      inlet(out,s,p.state);
      out<<'}';
      inlet_profile(out,p.state);
      out<<'}';
    }
    out<<']';
  }
  if(s.hierarchy.block_cells) {
    out<<R"(,"amr":{"block_cells":)"<<s.hierarchy.block_cells;
    if(!s.pdf.empty()) out<<R"(,"pdf":)"<<s.pdf;
    if(s.hierarchy.profile) out<<R"(,"profile":true)";
    if(s.hierarchy.thermal_moment) out<<R"(,"thermal_moment":true)";
    if(!s.hierarchy.subcell_digest.empty()) out<<R"(,"subcells":"subcells.d")";
    if(!s.hierarchy.adapt_json.empty()) out<<R"(,"adapt":)"<<s.hierarchy.adapt_json;
    if(s.hierarchy.region_seed) out<<R"(,"fine":"regions")";
    else if(!s.hierarchy.fine.empty()) {
      const auto& boxes=s.hierarchy.fine;
      out<<R"(,"fine":)";
      if(boxes.size()>1) out<<'[';
      for(std::size_t i=0;i<boxes.size();++i) {
        if(i) out<<',';
        out<<R"({"lower":)";
        triple(out,boxes[i].lower);
        out<<R"(,"upper":)";
        triple(out,boxes[i].upper);
        if(boxes[i].keep) out<<R"(,"keep":true)";
        out<<'}';
      }
      if(boxes.size()>1) out<<']';
    }
    if(s.spray) write_spray_input(out,s);
    out<<'}';
  } else if(s.spray) write_spray_input(out,s);
  out<<"}\n";
  out.close();
}
}  // namespace hundun::detail::combustor
