// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace hundun::detail {
namespace {
constexpr Status kMpi{StatusCode::mpi_failure,881U};
constexpr Status kIo{StatusCode::io_failure,881U};
constexpr Status kLarge{StatusCode::invalid_plan,881U};
constexpr unsigned fields=11;
using Row=std::array<double,fields>;
static_assert(sizeof(Row)==fields*sizeof(double));

// Only ranks on a physical wall contribute. Keep local storage proportional
// to the exposed area and reconstruct coordinates from the global grid once.
void collect(const GasRun& a,std::vector<Row>& out) {
  const auto n=a.patch.cells,b=a.patch.begin;
  const auto& g=a.input.grid;
  for(unsigned side=0;side<6;++side) {
    const auto& values=a.step.profiles[side];
    const unsigned d=side/2;
    const auto size=d==0?n.x:d==1?n.y:n.z;
    const std::size_t stride=d==0?1:d==1?std::size_t(n.x):std::size_t(n.x)*n.y;
    for(std::size_t row=0;row<values.size();++row) {
      const auto i=(row/stride*size+(side%2?size-1:0))*stride+row%stride;
      if(g.solid(i)) continue;
      const auto& q=values[row];
      out.push_back({double(side),double(b.z+int(i/n.x/n.y)),double(b.y+int(i/n.x%n.y)),
                     double(b.x+int(i%n.x)),double(g.port(side,i).kind==GasPortKind::no_slip),
                     q[0],q[1],q[2],q[3],q[4],q[5]});
    }
  }
}
}  // namespace

Status write_gas_residual(GasRun& a,const ApplicationRunOptions& options,
                          ApplicationRunReport& report) {
  double norm[]{a.step.mass_residual,a.step.fluid_volume};
  if(MPI_Allreduce(MPI_IN_PLACE,norm,2,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS) return kMpi;
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    const auto path=options.run_directory/"residual.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path))
      log<<"step,time_s,dt_s,volume_m3,rms_density_rate_kg_m3_s\n";
    log<<std::setprecision(17)<<report.accepted_steps<<','<<report.final_time<<','
       <<a.step.dt<<','<<norm[1]<<','<<std::sqrt(norm[0]/norm[1])<<'\n';
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:kIo;
  },&report.io_failure);
}

Status write_gas_profiles(GasRun& a,const ApplicationRunOptions& options,
                          ApplicationRunReport& report) {
  const auto& active=a.input.grid.wall_profiles;
  if(std::none_of(active.begin(),active.end(),[](bool x){return x;})) return {};
  std::vector<Row> here,all;
  std::vector<int> counts,offsets;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    collect(a,here);
    if(here.size()>INT_MAX/fields) return kLarge;
    if(!a.rank) {
      counts.resize(a.size);
      offsets.resize(a.size);
    }
    return {};
  });
  if(!status) return status;
  const int count=int(here.size()*fields);
  if(MPI_Gather(&count,1,MPI_INT,counts.data(),1,MPI_INT,0,a.comm)!=MPI_SUCCESS) return kMpi;
  status=output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    int sum{};
    for(int i=0;i<a.size;++i) {
      if(counts[i]>INT_MAX-sum) return kLarge;
      offsets[i]=sum;
      sum+=counts[i];
    }
    all.resize(sum/fields);
    return {};
  });
  if(!status) return status;
  if(MPI_Gatherv(here.data(),count,MPI_DOUBLE,all.data(),counts.data(),offsets.data(),
                 MPI_DOUBLE,0,a.comm)!=MPI_SUCCESS) return kMpi;
  return output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    std::sort(all.begin(),all.end());
    const auto path=options.run_directory/"wall_profile.csv";
    std::ostringstream log;
    if(!std::filesystem::exists(path))
      log<<"step,time_s,side,type,i,j,k,x_m,y_m,z_m,area_m2,pressure_Pa,"
           "viscous_x_Pa,viscous_y_Pa,viscous_z_Pa,heat_into_gas_W_m2,work_into_gas_W_m2\n";
    log<<std::setprecision(17);
    const AxisMetrics* axes[]{&a.geometry.x(),&a.geometry.y(),&a.geometry.z()};
    const char* names[]{"x-","x+","y-","y+","z-","z+"};
    for(const auto& row:all) {
      const auto side=unsigned(row[0]);
      const unsigned index[]{unsigned(row[3]),unsigned(row[2]),unsigned(row[1])};
      log<<report.accepted_steps<<','<<report.final_time<<','<<names[side]<<','
         <<(row[4]?"no_slip":"slip");
      for(auto i:index) log<<','<<i;
      double area=1.;
      if(a.input.grid.columns.data) {
        const Int3 i{int(index[0]),int(index[1]),int(index[2])};
        const auto p=a.input.channel.face(i,side,area);
        log<<','<<p.x<<','<<p.y<<','<<p.z;
      } else for(unsigned d=0;d<3;++d) {
        const auto i=index[d];
        if(d==side/2) log<<','<<axes[d]->faces().data[i+side%2];
        else {
          area*=axes[d]->widths().data[i];
          log<<','<<axes[d]->centres().data[i];
        }
      }
      if(!a.input.areas.empty()) area=a.input.areas[index[0]+side%2];
      log<<','<<area;
      for(unsigned k=5;k<fields;++k) log<<','<<row[k];
      log<<'\n';
    }
    return output_write_file(path,log.str(),true,&report.io_failure)?Status{}:kIo;
  },&report.io_failure);
}

}  // namespace hundun::detail
