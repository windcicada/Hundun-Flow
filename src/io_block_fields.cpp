// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "io_legacy_frame_detail.hpp"
#include "io_visit_detail.hpp"

#include <set>

namespace hundun::detail {
namespace {
using Bytes=std::vector<std::uint8_t>;

// Each file owns whole cells and shares only vertices. Cell fields use
// exactly the same units, order and chemistry as the Cartesian output.
Status piece(const BlockRun& s,const std::vector<std::string>& names,
             const std::vector<double>& data,Bytes& bytes) {
  const auto& b=s.mesh.grid;
  const auto n=b.n;
  const std::size_t points=std::size_t(n[0]+1)*(n[1]+1)*(n[2]+1);
  const std::size_t cells=std::size_t(n[0])*n[1]*n[2],count=s.wet.size();
  constexpr Status invalid{StatusCode::invalid_plan,kOutputInput};
  if(data.size()!=(names.size()+2)*count) return invalid;
  std::ostringstream header;
  header<<"# vtk DataFile Version 3.0\nHundun finite volumes; SI\n"
        <<"BINARY\nDATASET STRUCTURED_GRID\nDIMENSIONS "<<n[0]+1<<" "<<n[1]+1<<" "<<n[2]+1
        <<"\nPOINTS "<<points<<" double\n";
  bytes.reserve(24*points+(8*(names.size()+3)+1)*cells+4096);
  legacy::ascii(bytes,header.str());
  for(int k=0;k<=n[2];++k)
    for(int j=0;j<=n[1];++j)
      for(int i=0;i<=n[0];++i) {
        const auto x=b.node[b.index(i,j,k)];
        legacy::real(bytes,x.x);
        legacy::real(bytes,x.y);
        legacy::real(bytes,x.z);
      }
  legacy::ascii(bytes,"\nCELL_DATA "+std::to_string(cells)+
                      "\nSCALARS FluidMask unsigned_char 1\nLOOKUP_TABLE default\n");
  b.each([&](int p,int,int,int){bytes.push_back(b.wet[p]?1:0);});
  legacy::ascii(bytes,"\nSCALARS CellVolume double 1\nLOOKUP_TABLE default\n");
  b.each([&](int p,int,int,int){legacy::real(bytes,b.wet[p]?b.volume[p]:0.);});
  std::set<std::string> unique{"FluidMask","CellVolume"};
  std::size_t column{};
  for(std::size_t j=0;j<names.size();++j) {
    const auto label=visit_field_name(names[j]);
    if(!unique.insert(label).second) return invalid;
    const auto width=j==1?3:1;
    legacy::ascii(bytes,width==3?"\nVECTORS "+label+" double\n":
                  "\nSCALARS "+label+" double 1\nLOOKUP_TABLE default\n");
    b.each([&](int p,int,int,int) {
      const auto i=s.slot[p];
      for(int d=0;d<width;++d) legacy::real(bytes,i<0?0.:data[(column+d)*count+i]);
    });
    column+=width;
  }
  legacy::ascii(bytes,"\n");
  return {};
}
}  // namespace

Status write_block_fields(const GasRun& a,const ApplicationRunOptions& options,
                          ApplicationRunReport& report,const std::vector<std::string>& names,
                          const std::vector<double>& data) {
  const auto dir=options.run_directory/"Visit";
  auto* failure=&report.io_failure;
  auto status=output_create_directory(a.comm,a.rank,dir,failure);
  if(!status) return status;
  std::string index;
  status=output_collective_stage(a.comm,[&]() -> Status {
    if(a.rank) return {};
    return legacy::frame(dir,a.size,report.accepted_steps,report.final_time,
                         64UL*1024*1024,index);
  },failure);
  if(!status) return status;
  status=output_collective_stage(a.comm,[&]() -> Status {
    Bytes bytes;
    const auto result=piece(*a.blocks,names,data,bytes);
    if(!result) return result;
    const auto name=legacy::filename(report.accepted_steps,a.rank);
    if(!output_write_file(dir/(name+".tmp"),bytes,false,failure))
      return {StatusCode::io_failure,kOutputFile};
    std::filesystem::rename(dir/(name+".tmp"),dir/name);
    return {};
  },failure);
  return status?legacy::publish(a.comm,a.rank,dir,index,failure):status;
}
}  // namespace hundun::detail
