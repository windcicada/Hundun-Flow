// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_combustor_detail.hpp"
#include "io_output_detail.hpp"

#include <cmath>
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
