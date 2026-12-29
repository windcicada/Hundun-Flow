// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "data_ports.hpp"
#include "io_output_detail.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string_view>

namespace hundun::detail {

struct PortKey {
  unsigned side;
  std::size_t label;
  std::string_view name{};
};

// Use the final discrete flux, never a velocity reconstructed from a plot.
// Positive and negative flows are separated before spatial/time reduction.
template<class PatchKey>
Status write_port_flows(MPI_Comm comm,int rank,const std::filesystem::path& root,
                        std::uint64_t step,double time,double dt,const char* sample,
                        const std::vector<PortFlow>& local,PatchKey patch,
                        IoFailureContext& failure,const PortExchange* source=nullptr,
                        const std::vector<std::string>& names={}) {
  std::vector<double> values;
  const auto width=source?source->width:0;
  const bool split=source && !source->species_mass.empty();
  const auto count=width+3+std::size_t(split);
  auto status=output_collective_stage(comm,[&]() -> Status {
    if((split && (names.empty() || source->species_mass.size()!=local.size())) ||
       local.size()<6 || count<3 || local.size()>std::size_t(std::numeric_limits<int>::max())/count ||
       (source && (width!=PortExchange::first_species+(names.empty()?0:names.size()-1)
                   || source->rates.size()!=width*local.size())))
      return {StatusCode::invalid_plan,kOutputInput};
    values.reserve(count*local.size());
    for(const auto& row:local) {
      values.push_back(row.area_m2);
      values.push_back(row.inward_kg_s);
      values.push_back(row.outward_kg_s);
    }
    if(source) values.insert(values.end(),source->rates.begin(),source->rates.end());
    if(split) values.insert(values.end(),source->species_mass.begin(),source->species_mass.end());
    return {};
  });
  if(!status) return status;
  if(MPI_Reduce(rank?values.data():MPI_IN_PLACE,rank?nullptr:values.data(),
                int(values.size()),MPI_DOUBLE,MPI_SUM,0,comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,kOutputCollective};
  return output_collective_stage(comm,[&]() -> Status {
    if(rank) return {};
    const auto path=root/"ports.csv";
    std::ostringstream csv;
    if(!std::filesystem::exists(path))
      csv<<"step,time_s,dt_s,sample,face,patch,area_m2,in_kg_s,out_kg_s,net_in_kg_s\n";
    csv<<std::setprecision(17);
    // Share the wet area, slot ordering and reduction. A closed wall
    // can have zero mass and nonzero force or heat input.
    const auto rates_path=root/"port_exchange.csv";
    std::ostringstream rates;
        if(source && !std::filesystem::exists(rates_path)) {
      rates<<"step,time_s,dt_s,sample,face,patch,mass_kg_s,x_N,y_N,z_N,energy_W";
      for(const auto& name:names) {
        rates<<",\"Y_";
        for(char ch:name) {
          if(ch=='"') rates<<'"';
          rates<<ch;
        }
        rates<<"_kg_s\"";
      }
      if(split) rates<<",species_mass_kg_s";
      rates<<'\n';
    }
    rates<<std::setprecision(17);
    for(std::size_t i=0;i<local.size();++i) {
      const double area=values[3*i],in=values[3*i+1],out=values[3*i+2];
      if(!std::isfinite(area+in+out) || area<0. || in<0. || out<0.)
        return {StatusCode::numerical_failure,kOutputInput};
      if(area==0.) continue; // periodic or entirely covered
      const auto key=i<6?PortKey{unsigned(i),0}:patch(i-6);
      if(key.side>=6) return {StatusCode::invalid_plan,kOutputInput};
      auto face=[&](std::ostream& out) {
        if(key.name.empty()) out<<"xyz"[key.side/2]<<"-+"[key.side%2];
        else {
          out<<'"';
          for(char c:key.name) { if(c=='"') out<<'"'; out<<c; }
          out<<'"';
        }
        out<<','<<key.label;
      };
      csv<<step<<','<<time<<','<<dt<<','<<sample<<',';
      face(csv);
      csv<<','
         <<area<<','<<in<<','<<out<<','<<in-out<<'\n';
      if(source) {
        const auto* row=values.data()+3*local.size()+i*width;
        rates<<step<<','<<time<<','<<dt<<','<<sample<<',';
        face(rates);
        const double carrier=split?values[(width+3)*local.size()+i]:row[0];
        if(!std::isfinite(carrier)) return {StatusCode::numerical_failure,kOutputInput};
        double remainder=carrier;
        for(std::size_t j=0;j<width;++j) {
          if(!std::isfinite(row[j])) return {StatusCode::numerical_failure,kOutputInput};
          rates<<','<<row[j];
          if(j>=PortExchange::first_species) remainder-=row[j];
        }
        if(!names.empty()) rates<<','<<remainder;
        if(split) rates<<','<<carrier;
        rates<<'\n';
      }
    }
    if(!output_write_file(path,csv.str(),true,&failure) ||
       (source && !output_write_file(rates_path,rates.str(),true,&failure)))
      return {StatusCode::io_failure,kOutputFile};
    return {};
  },&failure);
}

// The region map is identical on all ranks, including those with no local
// contacts. The owner of the gas cell contributes area and signed heat once.
inline Status write_wall_heat(MPI_Comm comm,int rank,const std::filesystem::path& root,
                              std::uint64_t step,double time,double dt,const char* sample,
                              const std::vector<WallHeat>& zones,IoFailureContext& failure) {
  std::vector<double> values;
  auto status=output_collective_stage(comm,[&]() -> Status {
    if(zones.empty() || zones.size()>std::size_t(std::numeric_limits<int>::max())/3)
      return {StatusCode::invalid_plan,kOutputInput};
    values.reserve(3*zones.size());
    for(const auto& row:zones) {
      values.push_back(double(row.faces));
      values.push_back(row.area_m2);
      values.push_back(row.heat_w);
    }
    return {};
  });
  if(!status) return status;
  if(MPI_Reduce(rank?values.data():MPI_IN_PLACE,rank?nullptr:values.data(),
                int(values.size()),MPI_DOUBLE,MPI_SUM,0,comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,kOutputCollective};
  return output_collective_stage(comm,[&]() -> Status {
    if(rank) return {};
    const auto path=root/"walls.csv";
    std::ostringstream csv;
    if(!std::filesystem::exists(path))
      csv<<"step,time_s,dt_s,sample,zone,temperature_K,faces,area_m2,heat_into_gas_W\n";
    csv<<std::setprecision(17);
    for(std::size_t i=0;i<zones.size();++i) {
      const auto& zone=zones[i];
      const double count=values[3*i],area=values[3*i+1],heat=values[3*i+2];
      if(!std::isfinite(area+heat) || !(area>0.) || !(count>0.))
        return {StatusCode::numerical_failure,kOutputInput};
      csv<<step<<','<<time<<','<<dt<<','<<sample<<','<<zone.id<<','<<zone.temperature_k
         <<','<<count<<','<<area<<','<<heat<<'\n';
    }
    if(!output_write_file(path,csv.str(),true,&failure))
      return {StatusCode::io_failure,kOutputFile};
    return {};
  },&failure);
}
}  // namespace hundun::detail
