// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_combustor_detail.hpp"
#include "io_output_detail.hpp"

#include "io_gas_field_detail.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <cstdio>

namespace hundun::detail {
namespace {
constexpr Status kSeed{StatusCode::invalid_case,882U};

bool recorded(const BlockSeed& s) {
  auto matches=[](const std::filesystem::path& path,const std::string& digest) {
    RuntimeSha256Digest sha{};
    return runtime_sha256_file(path,sha) && digest==sha.data();
  };
  const auto previous=s.checkpoint.parent_path().parent_path();
  return matches(s.root/"case_inputs.json",s.inputs) &&
         matches(previous/"case_inputs.json",s.inputs) &&
         matches(s.checkpoint/"manifest",s.manifest) &&
         matches(s.checkpoint/"roundoff",s.roundoff) &&
         !check_case_inputs(s.root,{},previous).empty();
}

bool compatible(const GasCase& source,const GasCase& target) {
  if(!source.blocks || source.drops || source.phase!=target.phase ||
     source.digest!=target.digest || source.names!=target.names ||
     source.gas.thermo().fingerprint()!=target.gas.thermo().fingerprint()) return false;
  const auto& a=source.blocks->files;
  const auto& b=target.blocks->files;
  return a.config==b.config && a.vertices==b.vertices && a.stl==b.stl && a.fluid==b.fluid;
}
}  // namespace

// Rows follow Block::each and omit dry cells. The input contains
// absolute pressure and static temperature, not a solver-specific EOS.
Status load_block_values(GasRun& a) {
  static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
  const auto& files=a.input.blocks->files;
  const auto& fields=files.initial;
  const auto path=block_gas(files.decomp,a.rank);
  const auto& names=a.input.names;
  const auto& state=*a.blocks;
  const auto n=names.size()-1;
  const std::size_t offset=fields.check_conserved?7:5;
  const auto width=offset+fields.species.size();
  const auto bytes=width*sizeof(double);
  RuntimeSha256Digest hash{};
  if(!runtime_sha256_file(path,hash,true) || fields.sha256[a.rank]!=hash.data() ||
     std::filesystem::file_size(path)!=state.wet.size()*bytes) {
    std::fprintf(stderr,"INITIAL_FIELD rank=%d unexpected size or content for %s\n",
                 a.rank,path.string().c_str());
    return kSeed;
  }
  std::vector<std::size_t> column;
  for(const auto& species:fields.species) {
    const auto it=std::find(names.begin(),names.end(),species);
    if(it==names.end()) return kSeed;
    column.push_back(std::size_t(it-names.begin()));
  }
  std::ifstream in(path,std::ios::binary);
  if(!in) return kSeed;
  std::vector<double> row(width),y(n+1),check(n);
  GasRecovery recovered;
  recovered.primitive.fractions={check.data(),n};
  const std::uint16_t endian=1;
  const bool swap=*reinterpret_cast<const unsigned char*>(&endian)!=1;
  for(std::size_t i=0;i<state.wet.size();++i) {
    auto invalid=[&](const char* reason) {
      const auto& grid=state.mesh.grid;
      const int p=state.wet[i];
      std::fprintf(stderr,"INITIAL_FIELD rank=%d cell=%d,%d,%d %s\n",a.rank,
                   p%grid.stride[1]-1,p%grid.stride[2]/grid.stride[1]-1,
                   p/grid.stride[2]-1,reason);
      return kSeed;
    };
    if(!in.read(reinterpret_cast<char*>(row.data()),std::streamsize(bytes)))
      return invalid("short read");
    if(swap) for(auto& value:row) {
      auto* first=reinterpret_cast<unsigned char*>(&value);
      std::reverse(first,first+sizeof(value));
    }
    // Unlisted species remain zero. Check the input sum including the
    // dependent species before reconstructing it in transport order.
    double sum{};
    for(std::size_t j=0;j<column.size();++j) {
      const double v=row[offset+j];
      if(!(v>=0. && v<=1.)) return invalid("mass fraction");
      y[column[j]]=v;
      sum+=v;
    }
    if(std::abs(sum-1.)>1.e-12) return invalid("mass fraction sum");
    GasFieldPoint q{row[0],row[1],{row[2],row[3],row[4]},0.,0.,{y.data(),n}};
    auto& dst=a.states[i];
    if(!a.input.gas.conserve({q.p,q.t,q.u,q.y},dst) || !a.input.gas.recover(dst,recovered))
      return invalid("invalid primitive state or thermodynamic range");
    if(fields.check_conserved) {
      q.rho=row[5];
      q.energy=row[6];
      if(!(q.rho>0.) || !std::isfinite(q.rho) || !std::isfinite(q.energy) ||
         !q.consistent(dst.density,dst.energy_density))
        return invalid("density or total energy inconsistent with target EOS");
    }
  }
  integrate_gas(a,a.ledger.initial);
  return {};
}

// Load with the donor's identity, record sizes and time history. Only
// the gas state crosses to this run. Reuse the first RK buffer so no
// extra mesh, state field or per-cell interpolation is required.
Status seed_blocks(GasRun& a,IoFailureContext& failure) {
  const auto& s=*a.input.blocks->seed;
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    return !a.rank && !recorded(s)?kSeed:Status{};
  });
  if(!status) return status;
  GasRun old;
  old.comm=a.comm;
  old.rank=a.rank;
  old.size=a.size;
  old.blocks=a.blocks;
  old.patch=a.patch;
  old.wet_identity=a.wet_identity;
  status=output_collective_stage(a.comm,[&]() -> Status {
    if(!read_gas_case(s.root,old.input) || !compatible(old.input,a.input)) return kSeed;
    allocate_block_ledger(old);
    return {};
  });
  if(!status) return status;
  if(!old.input.blocks->matches(a.comm)) return kSeed;
  ApplicationRunReport source;
  auto& scratch=a.blocks->stage;
  scratch.commit(old);
  status=read_gas_restart(old,s.checkpoint,source);
  scratch.commit(old);
  if(!status) {
    failure=source.io_failure;
    return status;
  }
  status=output_collective_stage(a.comm,[&]() -> Status {
    GasRecovery q;
    std::vector<double> y(a.input.names.size()-1);
    q.primitive.fractions={y.data(),y.size()};
    for(const auto& cell:scratch.cells) if(!a.input.gas.recover(cell,q)) return kSeed;
    return {};
  });
  if(!status) return status;
  scratch.commit(a);
  status=output_collective_stage(a.comm,[&]() -> Status {
    integrate_gas(a,a.ledger.initial);
    for(double value:a.ledger.initial) if(!std::isfinite(value)) return kSeed;
    return {};
  });
  if(!status) return status;
  double total[]{a.ledger.initial[0],a.ledger.initial[4]};
  if(MPI_Allreduce(MPI_IN_PLACE,total,2,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,882U};
  if(!(total[0]>0.) || !std::isfinite(total[0]) || !std::isfinite(total[1])) return kSeed;
  if(!a.rank)
    std::fprintf(stdout,"GAS initial_field source_step=%llu source_time_s=%.17g "
                 "time_s=0 mass_kg=%.17g energy_j=%.17g\n",
                 static_cast<unsigned long long>(source.accepted_steps),source.final_time,
                 total[0],total[1]);
  return {};
}

}  // namespace hundun::detail
