// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "app_archive_detail.hpp"
#include "pdf_tcr_detail.hpp"
#include <cstdio>
namespace hundun::detail {
namespace {
namespace fs=std::filesystem;

template<class Fn> bool publish(CoastBlock& a, Fn fn) {
  bool ok=true;
  try { fn(); }
  catch (const std::exception& error) {
    std::fprintf(stderr,"COAST output rank=%d %s\n",a.rank,error.what());
    ok=false;
  }
  return a.minimum(ok)>0;
}

bool save_restart(CoastBlock& a,const CaseConfig& c,const CoastArchive& files) {
  const auto& input=files.input;
  const auto destination=files.log.root/input.restart_out;
  const auto staging=fs::path(destination.string()+".writing."+std::to_string(c.step));
  const auto previous=fs::path(destination.string()+".before."+std::to_string(c.step));
  if (!publish(a,[&] {
    if (a.rank) return;
    if (fs::is_symlink(destination) || fs::exists(previous) || !fs::create_directories(staging))
      throw std::runtime_error("restart generation already exists or target is a link");
    fs::copy(input.restart/"runtime_mesh",staging/"runtime_mesh",fs::copy_options::recursive);
  })) return false;
  if (!publish(a,[&] {
    auto identity="mesh_identity."+std::to_string(a.rank+1000).substr(1);
    fs::copy_file(input.restart/identity,staging/identity);
    if (a.scheme_d) write_tcr_history(a,staging,c.step);
    write_coast_restart(coast_restart_files(staging,a.rank),files.layout,{c.step,c.time,a.dt},
                        a.f("f"),a.pdf.state_width()*a.n,a.f("p"),a.n,{input.write_restart,input.write_pdf});
  })) return false;
  return publish(a,[&] {
    if (a.rank) return;
    const bool exists=fs::exists(destination);
    if (exists) fs::rename(destination,previous);
    try { fs::rename(staging,destination); }
    catch (...) {
      if (exists) fs::rename(previous,destination);
      throw;
    }
  });
}
}  // namespace

bool save_coast_archive(CoastBlock& a,const CaseConfig& c,CoastArchive& files,
                        CoastStepLog& log,bool stop) {
  const auto& input=files.input;
  const double begin=MPI_Wtime();
  CoastSaving saving{files.initial,input.stepsave,false,false,stop};
  if ((input.write_restart || input.write_pdf) && input.save_due(c.step,stop)) {
    if (!save_restart(a,c,files)) return false;
    saving.restart_written=true;
  }
  if (input.plot_due(c.step,stop)) {
    const auto dir=files.log.root/"Visit";
    if (!publish(a,[&] {
      if (!a.rank) fs::create_directories(dir);
    })) return false;
    if (!publish(a,[&] {
      write_coast_visit_block(dir,a,files.visit,c.step,input.pressure);
    })) return false;
    if (!publish(a,[&] {
      if (!a.rank) write_coast_visit_index(dir,c.step,input.ranks);
    })) return false;
    saving.visit_written=true;
  }
  if (!files.screen.write(a,c.step,c.time,log.dt_before,log.flow,log.rows,saving)) return false;
  if (!a.rank)
    std::printf("ARCHIVE step=%d restart=%d visit=%d output_s=%.6f\n",
                c.step,saving.restart_written,saving.visit_written,MPI_Wtime()-begin);
  return true;
}
}  // namespace hundun::detail
#endif
