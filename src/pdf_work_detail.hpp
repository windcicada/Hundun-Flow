// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "supersonic_case_detail.hpp"
#include "pdf_counter_detail.hpp"
#include "pdf_ensemble_detail.hpp"
#include <array>
#include <cstdio>
#include <vector>

namespace hundun::detail {

// Rank-local work. Draw once per accepted-step index; publish next only
// with the accepted fluid state. Fixed blocks and AMR use the same signs.
struct PdfWork {
  std::array<int,8> next{};
  std::vector<float> signs;
  std::vector<double> increment,sample,omega,rates,mean,offset,reserves;
  bool bad_seed{};
  std::uint64_t index{};
  struct Roots {
    double single{},seeded{},continued{},weak{},unresolved{},conflict{};
    double opposite{},negative{},inadmissible{},fold{};
    double kappa{},cd{},residual{},cross{},mass{},minimum{1.e300},maximum{};
  } roots;
  double mixed{},before{},forced{},limited{},loss{},max_change{},residual{},noisy{};
  double balanced{},contracted{},max_transfer{};
  double noise_limited{},noise_loss{},noise_gain{};
  std::string remap;
  void allocate(const GasPdf& plan,int width) {
    const int fields=plan.fields;
    signs.resize(3*fields);
    increment.resize(plan.extra(width));
    offset.resize(fields*(width-4));
    sample.resize(2*(width-5));
    omega.resize(width-4);
    rates.resize(fields);
    mean.resize(width-4);
  }
  void reset() {
    roots={};
    balanced=contracted=max_transfer=0.;
    noise_limited=noise_loss=noise_gain=0.;
    before=mixed=forced=limited=noisy=loss=residual=0.;
  }
  bool draw(const GasPdf& opt,MPI_Comm comm,int rank,std::uint64_t next_step) {
    const int n=opt.fields;
    index=next_step;
    next=opt.stream;
    int ok=1;
    if(!rank) {
      if(opt.coast) ok=coast_signs(next.data(),n,signs.data());
      else {
        std::array<std::array<double,3>,esf::maximum_fields> pairs{};
        ok=esf::detail::balanced_wiener(n,1.,{opt.seed,index,0,0,0,1},
                pairs.data(),pairs.size())==portable::Status::success;
        for(int f=0;f<n;++f) for(int j=0;j<3;++j)
          signs[f+n*j]=float(pairs[f][j]);
      }
      if(!ok) std::fprintf(stderr,"Requested PDF stream unavailable\n");
    }
    if(MPI_Bcast(&ok,1,MPI_INT,0,comm)!=MPI_SUCCESS || !ok) return false;
    if(opt.coast && MPI_Bcast(next.data(),8,MPI_INT,0,comm)!=MPI_SUCCESS) return false;
    return MPI_Bcast(signs.data(),3*n,MPI_FLOAT,0,comm)==MPI_SUCCESS;
  }
};

}  // namespace hundun::detail
