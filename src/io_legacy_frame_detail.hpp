// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.09
#pragma once

#include "io_output_detail.hpp"
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace hundun::detail::legacy {

inline std::string filename(std::uint64_t step,int rank) {
  return "s"+std::to_string(step)+"r"+std::to_string(rank)+".vtk";
}
inline void ascii(std::vector<std::uint8_t>& out,const std::string& text) {
  out.insert(out.end(),text.begin(),text.end());
}
inline void real(std::vector<std::uint8_t>& out,double value) {
  std::uint64_t bits;std::memcpy(&bits,&value,8);
  for(int i=56;i>=0;i-=8)out.push_back(static_cast<std::uint8_t>(bits>>i));
}

inline Status frame(const std::filesystem::path& directory,int ranks,std::uint64_t new_step,
                    double new_time,std::size_t limit,std::string& index) {
  const auto index_path=directory/"solution.visit";
  const std::string first="!NBLOCKS "+std::to_string(ranks)+"\n";
  index.clear();
  if(std::filesystem::exists(index_path)) {
    std::ifstream old(index_path,std::ios::binary|std::ios::ate);
    const auto length=old.tellg();
    if(!old || length<0 || static_cast<std::uint64_t>(length)>limit)
      return {StatusCode::io_failure,kOutputCapacity};
    index.resize(static_cast<std::size_t>(length));old.seekg(0);
    if(!old.read(index.data(),length) || index.rfind(first,0)!=0)
      return {StatusCode::invalid_plan,kOutputInput};
    std::istringstream prior(index);std::string line;std::getline(prior,line);
    double previous=-1.;std::uint64_t previous_step=0;
    while(std::getline(prior,line)) {
      if(line.rfind("!TIME ",0)!=0)return {StatusCode::invalid_plan,kOutputInput};
      std::istringstream time_text(line.substr(6));double time;std::string extra;
      if(!(time_text>>time) || (time_text>>extra) || !std::isfinite(time) || time<=previous)
        return {StatusCode::invalid_plan,kOutputInput};
      previous=time;
      for(int r=0;r<ranks;++r) {
        if(!std::getline(prior,line) || line.empty() || line[0]!='s')
          return {StatusCode::invalid_plan,kOutputInput};
        const auto separator=line.find('r');
        if(separator==std::string::npos)return {StatusCode::invalid_plan,kOutputInput};
        std::uint64_t step{};
        const auto parsed=std::from_chars(line.data()+1,line.data()+separator,step);
        if(parsed.ec!=std::errc{} || parsed.ptr!=line.data()+separator ||
           line!=filename(step,r) || (r==0 ? step<=previous_step : step!=previous_step))
          return {StatusCode::invalid_plan,kOutputInput};
        previous_step=step;
      }
    }
    if(new_time<=previous || new_step<=previous_step)
      return {StatusCode::invalid_plan,kOutputInput};
  } else index=first;
  std::ostringstream frame;frame<<std::setprecision(17)<<"!TIME "<<new_time<<'\n';
  for(int r=0;r<ranks;++r)frame<<filename(new_step,r)<<'\n';
  index+=frame.str();
  if(index.size()>limit)return {StatusCode::invalid_plan,kOutputCapacity};
  return {};
}

inline Status publish(MPI_Comm comm,int rank,const std::filesystem::path& directory,
                      const std::string& index,IoFailureContext* failure) {
  return output_collective_stage(comm,[&]() -> Status {
    if(rank!=0)return {};
    if(!output_write_file(directory/"solution.tmp",index,false,failure))
      return {StatusCode::io_failure,kOutputFile};
    std::filesystem::rename(directory/"solution.tmp",directory/"solution.visit");
    return output_sync_directory(directory,failure) ? Status{} : Status{StatusCode::io_failure,kOutputFile};
  },failure);
}

}  // namespace hundun::detail::legacy
