// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"
#include "io_physical_detail.hpp"
#include "io_visit_detail.hpp"
#include <algorithm>
#include <set>
#include "supersonic_case_detail.hpp"

#include <cstdio>
#include <stdexcept>

namespace hundun::detail {
namespace combustor {
namespace {
void output_map(std::ostream& out,const Setup& s) {
  out<<R"(,"field_output":)"<<quote(s.hierarchy.block_cells?"amr_view":"visit");
  if(s.hierarchy.profile) out<<R"(,"amr_profile":true)";
  if(s.hierarchy.thermal_moment) out<<R"(,"thermal_moment":true)";
  if(s.blocks) {
    out<<R"(,"grid":{"type":"grid_vv","partitions":)"<<s.blocks->files.vertices.size()
       <<R"(,"data":"cell","volume_m3":"CellVolume","fluid":"FluidMask")";
  } else {
    out<<R"(,"grid":{"cells":)";
    triple(out,s.cells);
    out<<R"(,"origin_m":)";
    triple(out,s.origin);
    out<<R"(,"length_m":)";
    triple(out,s.length);
    if(!s.axes_digest.empty()) out<<R"(,"axes_sha256":)"<<quote(s.axes_digest);
  }
  out<<R"(},"visit":{"pressure_pa":"Pressure","temperature_k":"Temperature",)"
     <<R"("density_kg_m3":"Density","velocity_m_s":"Velocity",)"
     <<(s.enthalpy_state()?R"("enthalpy_j_kg":"Enthalpy","gauge_pa":"PressureGauge",)":
                          R"("total_energy_j_m3":"TotalEnergyDensity",)")
     <<R"("mass_fractions":{)";
  std::set<std::string> used{"Density","Velocity","Pressure","Temperature","vtkGhostType"};
  if(s.enthalpy_state()) used.insert({"Enthalpy","PressureGauge"});
  if(s.blocks || !s.marker_digest.empty()) used.insert(s.hierarchy.block_cells?"FluidFraction":"FluidMask");
  for(std::size_t j=0;j<s.names.size();++j) {
    const auto& name=s.names[j];
    out<<(j?",":"")<<quote(name)<<':';
    if(s.enthalpy_state() && j+1==s.names.size()) {
      out<<"null";
      continue;
    }
    const auto key=visit_field_name(s.enthalpy_state()?name:gas_species_field(name));
    if(!used.insert(key).second)
      throw std::invalid_argument("ambiguous VisIt field "+key+" for species "+name);
    out<<quote(key);
  }
  out<<"}}";
}
}  // namespace

void write_common(const Setup& s,const Path& staging) {
  auto meta=file(staging/"material.json");
  meta<<R"({"units":"SI","solver":)"<<quote(s.pressure_based?"pressure":"density")
      <<R"(,"mechanism_sha256":)"<<quote(s.digest)<<R"(,"phase":)"<<quote(s.phase)
      <<R"(,"closure":)"<<quote(s.closure)
      <<R"(,"transport":)"<<quote(s.gas.transport)
      <<R"(,"chemistry":)"<<quote(s.gas.reactor_name())
      <<R"(,"chemistry_solver":)";
  if(s.gas.reacting()) chemistry_controls(meta,s.gas.integration);
  else meta<<"null";
  if(s.enthalpy_state() && s.gas.reacting() && (s.min_explicit || s.max_explicit))
    meta<<R"(,"reaction_temperature_k":{"minimum_k":)"<<s.reaction_range.minimum_k
        <<R"(,"maximum_k":)"<<s.reaction_range.maximum_k
        <<R"(,"upper_inclusive":false,"min_source":)"
        <<quote(s.min_explicit?"input":"default")<<R"(,"max_source":)"
        <<quote(s.max_explicit?"input":"default")<<'}';
  if(s.gas.striped) meta<<R"(,"chemistry_distribution":"striped")";
  if(s.gas.progress) meta<<R"(,"chemistry_integrator":")"<<integrator_name(s.gas.progress)<<'"';
  if(!s.sampling.empty()) meta<<R"(,"sampling":)"<<s.sampling;
  if(!s.pdf.empty()) meta<<R"(,"pdf":)"<<s.pdf;
  if(s.gas.mixing_c_z) {
    meta<<R"(,"reactor":"constant_volume","mixing":{"c_z":)"<<*s.gas.mixing_c_z;
    if(s.gas.max_mixing_step_s) meta<<R"(,"max_mixing_step_s":)"<<s.gas.max_mixing_step_s;
    meta<<'}';
  }
  if(s.teno()) meta<<R"(,"density":{"scheme":"teno","solver":"supersonic"})";
  if(s.layer_pressure) {
    meta<<R"(,"pressure":{"scheme":"muscl","time_integrator":"gkc")";
    if(s.layer_nested) meta<<R"(,"coupling":"nested")";
    if(s.layer_hybrid) meta<<R"(,"flux":"hybrid")";
    if(s.layer_frequency_hz>0.) meta<<R"(,"resolve_frequency_hz":)"<<s.layer_frequency_hz;
    meta<<'}';
  }
  if(s.block_pressure()) {
    meta<<R"(,"pressure":{"scheme":"pressure_correction")";
    if(s.blocks->time!=PressureTime::projected)
      meta<<R"(,"time_integrator":")"<<pressure_time(s.blocks->time)<<'"';
    if(s.blocks->segmented) meta<<R"(,"imex_table":"segmented")";
    if(s.blocks->hybrid) meta<<R"(,"flux":"hybrid")";
    if(s.blocks->nested) meta<<R"(,"coupling":)"<<quote(s.blocks->receiver?"receiver":"nested");
    if(s.blocks->time==PressureTime::imex) {
      const auto& t=s.blocks->tolerances;
      meta<<R"(,"nonlinear_tolerance":)"<<t.nonlinear
          <<R"(,"linear_relative_tolerance":)"<<t.relative
          <<R"(,"linear_absolute_tolerance":)"<<t.absolute
          <<R"(,"linear_policy":)"<<quote(t.policy());
    }
    if(s.blocks->passive_opening_step) meta<<R"(,"local_opening_step":"passive")";
    else if(s.blocks->local_opening_step) meta<<R"(,"local_opening_step":true)";
    if(s.blocks->acoustic_wall) meta<<R"(,"wall_trace":"acoustic")";
    if(s.blocks->frequency_hz>0.)
      meta<<R"(,"resolve_frequency_hz":)"<<s.blocks->frequency_hz;
    meta<<'}';
  }
  meta<<R"(,"species_diffusion":{"model":)";
  meta<<quote(s.gas.diffusion_name());
  if(s.gas.fixed_schmidt())
    meta<<R"(,"molecular_schmidt":)"<<s.gas.molecular_schmidt;
  if(s.gas.turbulence.kind!=TurbulenceKind::none)
    meta<<R"(,"turbulent_schmidt":)"<<s.gas.turbulence.turbulent_schmidt;
  meta<<R"(},"species":[)";
  for(std::size_t i=0;i<s.names.size();++i) meta<<(i?",":"")<<quote(s.names[i]);
  meta<<R"(],"molecular_weights_kg_kmol":[)";
  for(std::size_t i=0;i<s.weights.size();++i) meta<<(i?",":"")<<s.weights[i];
  meta<<R"(],"reference_temperature_k":)"<<s.reference_temperature
      <<R"(,"reference_enthalpy_j_kg":[)";
  for(std::size_t k=0;k<s.names.size();++k) meta<<(k?",":"")<<s.reference_h[k];
  meta<<R"(],"element_mass_fractions":{)";
  for(std::size_t e=0;e<s.element_names.size();++e) {
    meta<<(e?",":"")<<quote(s.element_names[e])<<":[";
    for(std::size_t k=0;k<s.names.size();++k)
      meta<<(k?",":"")<<s.elements[e*s.names.size()+k];
    meta<<']';
  }
  meta<<R"(},"combustibles":{)";
  bool start=true;
  for(const auto& [label,stream]:s.streams) if(!stream.combustibles.empty()) {
    meta<<(start?"":",")<<quote(label)<<":[";
    start=false;
    for(std::size_t k=0;k<stream.combustibles.size();++k)
      meta<<(k?",":"")<<quote(stream.combustibles[k]);
    meta<<']';
  }
  meta<<R"(},"streams":{)";
  bool first=true;
  for(const auto& [label,stream]:s.streams) {
    meta<<(first?"":",")<<'\n'<<quote(label)<<':';
    fractions(meta,s,stream);
    first=false;
  }
  meta<<'}';
  if(!s.oxygen_demand.empty()) {
    meta<<R"(,"oxygen_demand_kmol_atoms_kg":[)";
    for(std::size_t k=0;k<s.oxygen_demand.size();++k) meta<<(k?",":"")<<s.oxygen_demand[k];
    meta<<']';
  }
  if(!s.premixes.empty()) {
    meta<<R"(,"premixes":{)";
    bool initial_pair=true;
    for(const auto& [label,mix]:s.premixes) {
      meta<<(initial_pair?"":",")<<quote(label)
          <<R"(:{"fuel_stream":)"<<quote(mix.fuel)
          <<R"(,"oxidizer_stream":)"<<quote(mix.oxidizer)
          <<R"(,"equivalence_ratio":)"<<mix.phi
          <<R"(,"stoich_oxidizer_fuel_mass_ratio":)"<<mix.stoich_ratio
          <<R"(,"fuel_stream_mass_fraction":)"<<mix.fuel_fraction;
      if(mix.split_kg_s>0.) meta<<R"(,"split_target_kg_s":)"<<mix.split_kg_s;
      meta<<'}';
      initial_pair=false;
    }
    meta<<'}';
  }
  output_map(meta,s);
  // Block inventories require the actual distributed fluid mask.
  if(s.profile) {
    const auto& p=*s.profile;
    meta<<R"(,"initial_field":{"type":"profile")";
    if(s.blocks) meta<<R"(,"evaluation":"parallel")";
    else meta<<R"(,"sha256":)"<<quote(s.field.digest)<<R"(,"total_energy_j":)"<<s.field.energy;
    meta<<R"(,"uniform_role":"background","stream":)"<<quote(p.stream)
        <<R"(,"blend":)"<<quote(p.phi>0.?"equivalence_ratio":"mass_fraction")
        <<R"(,"temperature_k":)"<<p.temperature<<R"(,"center_m":)";
    triple(meta,p.center);
    meta<<R"(,"axis":)";
    triple(meta,p.axis);
    meta<<R"(,"radius_m":)"<<p.radius<<R"(,"width_m":)"<<p.width;
    if(!s.blocks) meta<<R"(,"active_cells":)"<<p.active<<R"(,"peak_weight":)"<<p.peak;
    meta<<'}';
  } else if(!s.field.digest.empty())
    meta<<R"(,"initial_field":{"solver":)"<<quote(s.field.source)
        <<R"(,"input_sha256":)"<<quote(s.field.inputs)<<R"(,"sha256":)"<<quote(s.field.digest)
        <<R"(,"source_step":)"<<s.field.step<<R"(,"source_time_s":)"<<s.field.time
        <<R"(,"total_energy_j":)"<<s.field.energy<<R"(,"uniform_role":"background"})";
  if(s.blocks) marker_metadata(meta,s);
  else {
  const auto& initial=s.startup;
  meta<<R"(,"startup":{"stream":)"<<quote(s.initial.stream)
      <<R"(,"temperature_k":)"<<s.initial.temperature
      <<R"(,"pressure_pa":)"<<s.initial.pressure
      <<R"(,"velocity_m_s":)";
  triple(meta,s.initial.velocity);
  meta<<R"(,"density_kg_m3":)"<<initial.density
      <<R"(,"enthalpy_j_kg":)"<<initial.enthalpy
      <<R"(,"cp_j_kg_k":)"<<initial.cp
      <<R"(,"fluid_volume_m3":)"<<initial.volume_m3
      <<R"(,"gas_mass_kg":)"<<initial.mass_kg
      <<R"(,"metered_in_kg_s":)"<<initial.metered_kg_s
      <<R"(,"velocity_reference_in_kg_s":)"<<initial.velocity_kg_s
      <<R"(,"initial_outlet_kg_s":)"<<initial.outward_kg_s
      <<R"(,"liquid_feed_kg_s":)"<<initial.liquid_kg_s<<'}';
  if(!s.regions.empty()) {
    meta<<R"(,"initial_regions":[)";
    for(const auto& r:s.regions) {
      if(&r!=s.regions.data()) meta<<',';
      meta<<R"({"lo_m":)";
      triple(meta,r.lo_m);
      meta<<R"(,"hi_m":)";
      triple(meta,r.hi_m);
      meta<<R"(,"lower":)";
      triple(meta,r.lower);
      meta<<R"(,"upper":)";
      triple(meta,r.upper);
      if(r.zone) meta<<R"(,"zone":)"<<r.zone;
      meta<<R"(,"temperature_k":)"<<r.state.temperature
          <<R"(,"stream":)"<<quote(r.state.stream)
          <<R"(,"density_kg_m3":)"<<r.density<<R"(,"enthalpy_j_kg":)"<<r.enthalpy
          <<R"(,"fluid_volume_m3":)"<<r.volume_m3<<'}';
    }
    meta<<']';
  }
  }
  if(s.gas.turbulence.kind!=TurbulenceKind::none) {
    meta<<R"(,"turbulence":)";
    turbulence(meta,s,true);
  }
  if(!s.blocks) {
  if(!s.marker_digest.empty())
    meta<<R"(,"fluid":{"file":"fluid.d","field":)"<<quote(s.hierarchy.block_cells?"FluidFraction":"FluidMask")
        <<R"(,"cells":)"<<s.fluid_cells
        <<R"(,"sha256":)"<<quote(s.marker_digest)<<'}';
  if(!s.hierarchy.subcell_digest.empty()) {
    const auto& g=s.hierarchy.subcells;
    meta<<R"(,"subcells":{"file":"subcells.d","ratio":)"<<g.ratio
        <<R"(,"mixed_parents":)"<<g.mixed.size()
        <<R"(,"sha256":)"<<quote(s.hierarchy.subcell_digest)<<'}';
  }
  if(!s.internal_walls.empty()) {
    meta<<R"(,"internal_walls":[)";
    bool comma=false;
    for(const auto& w:s.internal_walls) {
      meta<<(comma?",":"")<<R"({"zone":)"<<w.id<<R"(,"temperature_k":)"<<w.temperature_k
          <<R"(,"faces":)"<<w.faces<<R"(,"area_m2":)"<<w.area_m2<<'}';
      comma=true;
    }
    meta<<']';
  }
  meta<<R"(,"boundaries":{)";
  for(unsigned i=0;i<6;++i) {
    const auto& face=s.faces[i];
    const auto* kind=face.kind==Port::inlet?"inlet":
        face.kind==Port::pressure_outlet?"pressure_outlet":
        face.kind==Port::no_slip?"no_slip":face.kind==Port::slip?"slip":"periodic";
    meta<<(i?",":"")<<quote(sides[i])<<R"(:{"type":)"<<quote(kind);
    if(face.wall_temperature) meta<<R"(,"temperature_k":)"<<*face.wall_temperature;
    if(face.isentropic) meta<<R"(,"response":"isentropic")";
    if(face.kind==Port::inlet) meta<<R"(,"stream":)"<<quote(face.state.stream);
    if(face.state.supply)
      meta<<R"(,"target_kg_s":)"<<face.state.supply->rate_kg_s;
    if(face.kind==Port::inlet || face.kind==Port::pressure_outlet || face.perforated)
      meta<<R"(,"area_m2":)"<<face.open_area_m2;
    if(face.perforated)
      meta<<R"(,"inlet_area_m2":)"<<face.inlet_area_m2
          <<R"(,"wall_area_m2":)"<<face.wall_area_m2
          <<R"(,"target_kg_s":)"<<face.reference_kg_s;
    if(face.kind==Port::inlet && !face.state.supply) {
      if(!face.background_active) meta<<R"(,"background_active":false)";
      meta<<R"(,"velocity_reference_in_kg_s":)"<<face.reference_kg_s;
    }
    if(face.kind==Port::pressure_outlet)
      meta<<R"(,"backflow_stream":)"<<quote(face.state.stream)
          <<R"(,"initial_outlet_kg_s":)"<<face.reference_kg_s;
    meta<<'}';
  }
  meta<<'}';
  if(!s.patches.empty()) {
    meta<<R"(,"inlet_patches":[)";
    for(std::size_t k=0;k<s.patches.size();++k) {
      const auto& p=s.patches[k];
      const auto& b=p.window;
      meta<<(k?",":"")<<R"({"id":)"<<k+1<<R"(,"side":)"<<quote(sides[p.face])
          <<R"(,"stream":)"<<quote(p.state.stream);
      inlet_profile(meta,p.state);
      if(p.zone || p.remainder) meta<<R"(,"zone":)"<<p.zone;
      meta<<R"(,"area_m2":)"<<p.open_area_m2;
      if(!p.state.supply) meta<<R"(,"velocity_reference_in_kg_s":)"<<p.reference_kg_s;
      if(p.state.supply)
        meta<<R"(,"target_kg_s":)"<<p.state.supply->rate_kg_s
            <<R"(,"mass_flux_kg_m2_s":)"<<p.state.supply->flux_kg_m2_s;
      if(p.state.supply && !p.state.supply->split_from.empty())
        meta<<R"(,"split_from":)"<<quote(p.state.supply->split_from);
      if(p.immersed) {
        meta<<R"(,"internal":true,"temperature_k":)"<<p.state.temperature<<R"(,"direction":)";
        triple(meta,p.state.supply->direction);
      } else if(!p.rows.empty()) inlet_rows(meta,p.rows);
      else meta<<R"(,"window":[)"<<b[0]<<','<<b[1]<<','<<b[2]<<','<<b[3]<<']';
      meta<<'}';
    }
    meta<<']';
  }
  }
  if(s.spray) {
    const auto& liquid=*s.spray;
    if(s.gas.reacting()) {
      meta<<R"(,"reaction_fuels":[)";
      for(std::size_t k=0;k<s.fuels.species.size();++k)
        meta<<(k?",":"")<<quote(s.fuels.species[k]);
      meta<<']';
    }
    meta<<R"(,"spray":{"vapor":)"<<quote(liquid.vapor)
        <<R"(,"evaporation":)"<<quote(liquid.evaporation)
        <<R"(,"liquid_fingerprint":)"<<liquid.plan.liquid_fingerprint
        <<R"(,"reference_k":)"<<liquid.reference_k
        <<R"(,"liquid_enthalpy_j_kg":)"<<liquid.liquid_enthalpy
        <<R"(,"injectors":)"<<liquid.plan.injectors.size();
    if(liquid.plan.reversible) meta<<R"(,"reversible":true)";
    if(s.blocks)
      meta<<R"(,"breakup":)"<<quote(liquid.plan.breakup==SprayBreakupModel::tab?"tab":"none")
          <<R"(,"sampling":"cell","ownership":"wet_i_fast")";
    else if(!liquid.fixed && liquid.plan.breakup==SprayBreakupModel::tab)
      meta<<R"(,"breakup":"tab","sampling":"leaf_departure","tension_n_m":)"<<liquid.tension;
    bool first_number=true;
    for(const auto& j:liquid.plan.injectors) if(j.number_distribution) {
      const auto& d=*j.number_distribution;
      meta<<(first_number?R"(,"number_distributions":[)":",")<<R"({"injector":)"<<j.id
          <<R"(,"multiplicity":)"<<d.multiplicity<<R"(,"nodes":)"<<d.knots.size()
          <<R"(,"site_law":)"<<quote(d.nearest?"nearest":"uniform")
          <<R"(,"repeats":)"<<quote(d.last_at_site?"last_at_site":"independent")
          <<R"(,"mass_flow_rate_kg_per_s":)"<<j.mass_flow_rate_kg_per_s<<'}';
      first_number=false;
    }
    if(!first_number) meta<<']';
    bool first_ring=true;
    for(const auto& j:liquid.plan.injectors) if(j.ring) {
      const auto& r=*j.ring;
      meta<<(first_ring?R"(,"rings":[)":",")<<R"({"injector":)"<<j.id
          <<R"(,"sites":)"<<(r.sites.empty()?r.count:r.sites.size())
          <<R"(,"anchor_id":)"<<(r.sites.empty()?1:r.sites.front().id)
          <<R"(,"radius_m":)"<<r.radius_m<<R"(,"mass_flow_rate_kg_per_s":)"<<j.mass_flow_rate_kg_per_s<<'}';
      first_ring=false;
    }
    if(!first_ring) meta<<']';
    if(s.gas.reacting())
      meta<<R"(,"combustible":)"<<(liquid.combustible?"true":"false");
    meta<<'}';
  }
  meta<<"}\n";
  meta.close();

  auto run=file(staging/"run.json");
  run<<R"({"mode":"new","output":)"<<quote(s.output);
  if(s.steps) run<<R"(,"steps":)"<<s.steps;
  if(s.end_time>0.) run<<R"(,"end_time":)"<<s.end_time;
  run<<R"(,"max_dt":)"<<s.max_dt
     <<R"(,"restart_interval":)"<<s.restart_interval
     <<R"(,"output_interval":)"<<s.output_interval;
  if(!s.field.digest.empty()) run<<R"(,"initial_field":)"<<quote(s.field.digest);
  if(s.diagnostics_interval) run<<R"(,"diagnostics_interval":)"<<s.diagnostics_interval;
  if(s.enthalpy_state()) {
    const auto& q=s.initial;
    run<<R"(,"initial_state":[)"<<q.pressure<<','<<q.temperature<<','<<q.velocity.x
       <<','<<q.velocity.y<<','<<q.velocity.z;
    const auto& y=s.streams.at(q.stream).mass;
    for(std::size_t k=0;k+1<y.size();++k) run<<','<<y[k];
    run<<']';
    if(!s.regions.empty()) {
      run<<R"(,"initial_regions":[)";
      for(const auto& r:s.regions) {
        if(&r!=s.regions.data()) run<<',';
        run<<'['<<r.lower.x<<','<<r.lower.y<<','<<r.lower.z
           <<','<<r.upper.x<<','<<r.upper.y<<','<<r.upper.z<<','<<r.state.temperature;
        const auto& values=s.streams.at(r.state.stream).mass;
        for(std::size_t k=0;k+1<values.size();++k) run<<','<<values[k];
        run<<']';
      }
      run<<']';
    }
  }
  run<<"}\n";
  run.close();
}

}  // namespace combustor

Status prepare_case(const std::filesystem::path& input,
                    const std::filesystem::path& output,
                    std::string_view solver) noexcept {
  namespace fs=std::filesystem;
  constexpr Status invalid{StatusCode::invalid_case,10510U};
#ifndef HUNDUN_REACTING_CANTERA
  (void)input;
  (void)output;
  (void)solver;
  std::fprintf(stderr,"prepare requires HUNDUN_ENABLE_REACTING_CANTERA\n");
  return invalid;
#else
  fs::path stage;
  bool own=false;
  try {
    if(!output.has_filename() || fs::exists(output))
      throw std::invalid_argument("choose a new case directory");
    stage=output;
    stage+=".preparing";
    own=fs::create_directory(stage);
    if(!own) throw std::runtime_error("case preparation directory already exists");
    const auto s=combustor::read_setup(input,stage,solver);
    combustor::write_common(s,stage);
    Status status;
    if(s.enthalpy_state()) {
      combustor::write_pressure(s,stage);
      ValidatedModel model;
      status=CaseCompiler::load_and_compile(MPI_COMM_SELF,stage,model);
    } else {
      combustor::write_density(s,stage);
      GasCase model;
      status=read_gas_case(stage,model);
      if(status && s.blocks && s.blocks->physical) {
        PhysicalManifest manifest;
        if(!read_physical(model,manifest))
          throw std::invalid_argument("physical manifest is unreadable or incompatible with this case");
      }
    }
    if(!status) throw std::invalid_argument("native input rejected, detail "+
                                            std::to_string(status.detail));
    record_case_inputs(stage);
    if(fs::exists(output)) throw std::runtime_error("destination already exists");
    fs::rename(stage,output);
    std::printf("PREPARED solver=%s phase=%s species=%zu closure=%s transport=%s\n",
                s.pressure_based?"pressure":"density",s.phase.c_str(),s.names.size(),
                s.closure.c_str(),s.gas.transport.c_str());
    if(s.blocks) std::printf("GRID type=grid_vv ranks=%zu geometry=on_start scheme=%s\n",
                            s.blocks->files.vertices.size(),s.block_pressure()?"pressure_correction":"hllc");
    if(s.blocks && s.blocks->segmented)
      std::printf("PRESSURE imex_table=segmented selection=conditional\n");
    if(s.teno()) std::printf("DENSITY scheme=teno solver=supersonic flux=acoustic_split\n");
    const auto& gas=s.gas;
    std::printf("CHEMISTRY model=%s",gas.reactor_name());
    if(gas.reacting())
      std::printf(" rtol=%.12g atol=%.12g max_steps=%d",gas.integration.relative,
                  gas.integration.absolute,gas.integration.steps);
    std::printf("\nSPECIES_DIFFUSION model=%s",gas.diffusion_name());
    if(gas.fixed_schmidt()) std::printf(" Sc=%.12g",gas.molecular_schmidt);
    std::printf("\n");
    const auto& a=s.startup;
    if(s.blocks && s.spray)
      std::printf("INPUT_ESTIMATE inventory=on_start liquid_feed_kg_s=%.12g\n",a.liquid_kg_s);
    else if(a.open || s.spray)
      std::printf("INPUT_ESTIMATE volume_m3=%.12g gas_mass_kg=%.12g metered_in_kg_s=%.12g "
                  "velocity_reference_in_kg_s=%.12g initial_outlet_kg_s=%.12g liquid_feed_kg_s=%.12g\n",
                  a.volume_m3,a.mass_kg,a.metered_kg_s,a.velocity_kg_s,a.outward_kg_s,a.liquid_kg_s);
    return {};
  } catch(const std::exception& e) {
    std::fprintf(stderr,"prepare: %s\n",e.what());
    if(own) {
      std::error_code ignored;
      for(auto* filename:{"case.json","supersonic.json","run.json","material.json",
                          "thermophysics.d","mechanism.yaml","axes.dat","liquid.asset","fluid.d","initial.gas","case_inputs.json"})
        fs::remove(stage/filename,ignored);
      // Only a fresh stage created above can contain a bundled grid.
      fs::remove_all(stage/"Decomp",ignored);
      fs::remove(stage,ignored);
    }
    return invalid;
  }
#endif
}

}  // namespace hundun::detail
