// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "chem_rates_detail.hpp"

namespace hundun::detail {

// Isolated DVODE session for a serial seven-species reactor. Supply a
// double precision DVODE entry with 32-bit integers. Its COMMON state must
// not be shared across concurrent calls. No library is linked by default.
struct JlVode {
  using Rhs = void (*)(int*,double*,double*,double*,double*,int*);
  using Entry = void (*)(Rhs,int*,double*,double*,double*,int*,double*,
                         double*,int*,int*,int*,double*,int*,int*,int*,
                         void (*)(),int*,double*,int*);
  Entry solve;
  double relative;
  std::array<double,7> absolute;
  int max_steps;

  struct Work {
    int status, steps, evaluations, jacobians;
  };

  template<class Rates>
  bool advance(const Rates& rates, std::array<double,7>& y, double dt,
               Work& work) const {
    if (!solve || current || !(dt>0 && relative>=0 && max_steps>=0))
      return false;
    for (double tolerance : absolute)
      if (!(tolerance>0)) return false;
    double time = 0., rtol = relative, user = 0.;
    auto atol = absolute;
    auto trial = y;
    int equations = 7, tolerance = 2, task = 1, state = 1, options = 1;
    int method = 22, real_size = 183, int_size = 37, index = 0;
    double real_work[183]{};
    int int_work[37]{};
    int_work[5] = max_steps;
    current = &rates;
    options = max_steps ? 1 : 0;
    solve(rhs<Rates>,&equations,trial.data(),&time,&dt,&tolerance,&rtol,atol.data(),
          &task,&state,&options,real_work,&real_size,int_work,&int_size,
          unused,&method,&user,&index);
    current = nullptr;
    work = {state,int_work[10],int_work[11],int_work[12]};
    if (state!=2 || time!=dt) return false;
    y = trial;
    return true;
  }

 private:
  inline static thread_local const void* current = nullptr;
  template<class Rates>
  static void rhs(int*, double*, double* y, double* dy, double*, int*) noexcept {
    (*static_cast<const Rates*>(current))(y,dy);
  }
  static void unused() noexcept {}  // MF=22 uses an internal dense Jacobian.
};

}  // namespace hundun::detail
