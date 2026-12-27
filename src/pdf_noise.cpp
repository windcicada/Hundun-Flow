// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_counter_detail.hpp"
#ifdef HUNDUN_COAST_RUNTIME
#include "app_step_detail.hpp"

namespace hundun::detail {

// libgfortran.so.5 rank-one descriptor for RANDOM_SEED. Only the root
// consumes that stream. The checkpoint stores its post-draw state.
struct Seed {
  int* data;
  std::int64_t offset=-1;
  std::uint64_t length=4;
  std::int32_t version=0;
  std::int8_t rank=1, type=1;
  std::int16_t attribute=0;
  std::int64_t span=4, stride=1, first=1, last=8;
};
extern "C" void _gfortran_random_seed_i4(int*,Seed*,Seed*);
extern "C" void _gfortran_random_r4(float*);

int random_seed_length() {
  int n=0;
  _gfortran_random_seed_i4(&n,nullptr,nullptr);
  return n;
}

void seed_pdf(CoastBlock& a, std::array<int,8> input) {
  Seed start{input.data()}, saved{a.i("random")};
  _gfortran_random_seed_i4(nullptr,&start,nullptr);
  float sample{};
  _gfortran_random_r4(&sample);
  _gfortran_random_seed_i4(nullptr,nullptr,&saved);
}

static void draw(int* state,int fields,float* x) {
  Seed seed{state};
  _gfortran_random_seed_i4(nullptr,&seed,nullptr);
  for (int i=0;i<fields;i+=2) for (int j=0;j<3;++j) {
    float z;
    _gfortran_random_r4(&z);
    x[i+fields*j]=z>=.5f ? 1.f : -1.f;
    x[i+fields*j+1]=-x[i+fields*j];
  }
  _gfortran_random_seed_i4(nullptr,nullptr,&seed);
}

bool coast_signs(int* state,int fields,float* signs) {
  if(random_seed_length()!=8) return false;
  draw(state,fields,signs);
  return true;
}

bool sample_pdf(CoastBlock& a) {
  const int fields=a.pdf.fields;
  auto* x=a.f("xrand");
  if(!a.rank) draw(a.i("random"),fields,x);
  return MPI_Barrier(a.comm)==MPI_SUCCESS &&
         MPI_Bcast(x,3*fields,MPI_FLOAT,0,a.comm)==MPI_SUCCESS;
}

}  // namespace hundun::detail
#else
namespace hundun::detail {
bool coast_signs(int*,int,float*) {return false;}
}
#endif
