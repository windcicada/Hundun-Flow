// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "data_case_hash_detail.hpp"
#include "io_output_detail.hpp"

#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>

namespace hundun::detail {
namespace {
constexpr Status kField{StatusCode::invalid_case,877U};
constexpr std::uint64_t cell_bytes=24;

double value(const unsigned char* p) noexcept {
  static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
  std::uint64_t bits{};
  for(unsigned j=0;j<8;++j) bits|=std::uint64_t(p[j])<<(8*j);
  double x{};
  std::memcpy(&x,&bits,sizeof(x));
  return x;
}
}  // namespace

// An optional dense Cartesian velocity field is a cold initial condition.
// Rows are local reads. No rank stores the complete global velocity field.
Status load_gas_velocity(GasRun& run) {
  auto& input=run.input;
  std::uint64_t local{};
  const auto done=output_collective_stage(run.comm,[&]() -> Status {
    const auto size=input.mesh.exact_cells,n=run.patch.cells,b=run.patch.begin;
    auto bytes=cell_bytes;
    for(int m:{size.x,size.y,size.z}) {
      if(m<=0 || bytes>std::uint64_t(std::numeric_limits<std::streamoff>::max())/m)
        return kField;
      bytes*=m;
    }
    std::ifstream stream(input.velocity_file,std::ios::binary|std::ios::ate);
    if(!stream || stream.tellg()!=std::streamoff(bytes)) return kField;
    std::vector<unsigned char> row(cell_bytes*n.x);
    for(int z=0;z<n.z;++z) for(int y=0;y<n.y;++y) {
      const auto start=((std::uint64_t(b.z+z)*size.y+b.y+y)*size.x+b.x);
      stream.seekg(std::streamoff(start*cell_bytes));
      if(!stream.read(reinterpret_cast<char*>(row.data()),std::streamsize(row.size()))) return kField;
      for(int x=0;x<n.x;++x) {
        const auto* p=row.data()+x*cell_bytes;
        auto& u=run.states[(std::size_t(z)*n.y+y)*n.x+x];
        const auto rho=u.density;
        auto& m=u.momentum_density;
        auto kinetic=[&](){return .5*(m.x*m.x+m.y*m.y+m.z*m.z)/rho;};
        const double internal=u.energy_density-kinetic();
        m={rho*value(p),rho*value(p+8),rho*value(p+16)};
        u.energy_density=internal+kinetic();
        if(!std::isfinite(u.energy_density)) return kField;
        case_input::Hash64 cell;
        cell.integer(start+x);
        cell.bytes(p,cell_bytes);
        local+=cell.finish();
      }
    }
    integrate_gas(run,run.ledger.initial);
    return {};
  });
  if(!done) return done;
  // Attach the field to the case identity independently of partitioning.
  std::uint64_t global{};
  if(MPI_Allreduce(&local,&global,1,MPI_UINT64_T,MPI_SUM,run.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,877U};
  case_input::Hash64 tag;
  tag.integer(input.identity);
  tag.integer(global);
  input.identity=tag.finish();
  return {};
}

}  // namespace hundun::detail
