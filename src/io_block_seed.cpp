// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_combustor_detail.hpp"
#include "io_output_detail.hpp"

#include "io_gas_field_detail.hpp"
#include "io_physical_detail.hpp"
#include "pdf_blocks_detail.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <cstdio>
#include <system_error>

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

// Physical gas data are in transport order, already per unit volume.
// Read only owned wet cells. No primitive round trip or closure repair.
Status load_block_physical(GasRun& a,const PhysicalPart& part) {
  static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
  const auto count=a.states.size();
  const auto ns=a.input.gas.thermo().independent_species_count();
  const auto* pdf=a.blocks->pdf.get();
  const auto material=std::size_t(a.input.block_pdf.fields)*(ns+1);
  const auto width=5+ns+material;
  const auto bytes=width*sizeof(double);
  const auto invalid=[&](const char* why) {
    std::fprintf(stderr,"PHYSICAL rank=%d gas %s\n",a.rank,why);
    return kSeed;
  };
  if(part.wet!=count || count!=a.blocks->wet.size() ||
     bool(pdf)!=bool(a.input.block_pdf.fields) ||
     (pdf && (std::size_t(pdf->material)!=material ||
              std::size_t(pdf->stride)!=material+(a.input.block_pdf.root?4U:0U) ||
              a.samples.size()!=count*std::size_t(pdf->stride))))
    return invalid("wet count or sample layout mismatch");
  std::error_code error;
  if(bytes>std::size_t(std::numeric_limits<std::streamsize>::max()) ||
     count>std::numeric_limits<std::uintmax_t>::max()/bytes ||
     std::filesystem::file_size(part.gas,error)!=std::uintmax_t(count)*bytes || error)
    return invalid("unexpected shard length");
  RuntimeSha256Digest hash{};
  if(!runtime_sha256_file(part.gas,hash,true) || part.gas_sha256!=hash.data())
    return invalid("shard digest mismatch");
  std::ifstream in(part.gas,std::ios::binary);
  if(!in) return invalid("cannot open shard");
  const std::uint16_t endian=1;
  const bool swap=*reinterpret_cast<const unsigned char*>(&endian)!=1;
  const auto chunk=std::max<std::size_t>(1,65536/bytes);
  std::vector<double> data(std::min(count,chunk)*width),y(ns);
  GasRecovery state;
  state.primitive.fractions={y.data(),ns};
  for(std::size_t first=0;first<count;) {
    const auto n=std::min(chunk,count-first);
    if(!in.read(reinterpret_cast<char*>(data.data()),std::streamsize(n*bytes)))
      return invalid("short read");
    if(swap) for(std::size_t k=0;k<n*width;++k) {
      auto* p=reinterpret_cast<unsigned char*>(data.data()+k);
      std::reverse(p,p+sizeof(double));
    }
    for(std::size_t j=0;j<n;++j) {
      const auto i=first+j;
      const auto* row=data.data()+j*width;
      auto& cell=a.states[i];
      cell.density=row[0];
      cell.momentum_density={row[1],row[2],row[3]};
      cell.energy_density=row[4];
      if(ns) std::copy_n(row+5,ns,cell.species_density.data);
      if(!a.input.gas.recover(cell,state)) {
        std::fprintf(stderr,"PHYSICAL rank=%d wet_row=%zu invalid mean gas\n",a.rank,i);
        return kSeed;
      }
      if(pdf) {
        auto* sample=a.samples.data()+i*pdf->stride;
        std::copy_n(row+5+ns,material,sample);
        // Near zero total energy the signed field offsets can cancel to
        // roundoff above the carrier tolerance. Preserve the conserved mean.
        const int fields=a.input.block_pdf.fields;
        const double ref=std::max(cell.density,std::abs(cell.energy_density));
        double sum{},magnitude{};
        for(std::size_t k=ns;k<material;k+=ns+1) {
          sum+=sample[k];
          magnitude+=std::abs(sample[k]);
        }
        if(std::isfinite(magnitude) && std::abs(sum)>2.e-12*ref*fields &&
           std::abs(sum)<=std::numeric_limits<double>::epsilon()*magnitude) {
          const double shift=sum/fields;
          for(std::size_t k=ns;k<material;k+=ns+1) sample[k]-=shift;
        }
        // The file contains physical deviations only. No TCR branch is known.
        std::fill(sample+material,sample+pdf->stride,0.);
      }
    }
    first+=n;
  }
  if(in.peek()!=std::char_traits<char>::eof() || in.bad()) return invalid("trailing data or read error");
  integrate_gas(a,a.ledger.initial);
  for(double v:a.ledger.initial) if(!std::isfinite(v)) return invalid("nonfinite inventory");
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
