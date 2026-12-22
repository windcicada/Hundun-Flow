// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "pdf_recovery_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace hundun::detail::spray_pdf {

// Orthonormal basis for the zero-sum subspace of four realizations.
// Each row selects one of the three ways to split them into two pairs.
using Modes=std::array<std::array<double,8>,3>;
inline Modes contrasts(const std::array<std::array<double,8>,4>& x) {
  Modes b{};
  for (int i=0;i<3;++i)
    for (int j=0;j<8;++j)
      b[i][j]=.5*((x[0][j]-x[1+(i+1)%3][j])+(x[i+1][j]-x[1+(i+2)%3][j]));
  return b;
}

// Change only the orientation of the sign-odd increments. For a rotation
// in the (i,k) plane the contraction with the specific-volume gradient
// becomes c + a*cos(theta) + b*sin(theta). At least one diagonal c is
// no more than one third of the trace in the signed direction.
inline double balance_volume(const Modes& g,const Modes& u,
                           std::array<std::array<float,8>,4>& fields) {
  double product[3][3]{};
  for (int i=0;i<3;++i)
    for (int k=0;k<3;++k)
      for (int j=0;j<8;++j) product[i][k]+=g[i][j]*u[k][j];
  const double trace=product[0][0]+product[1][1]+product[2][2];
  if (trace==0.) return 0.;
  double best=0.;
  int axis=0;
  for (int l=0;l<3;++l) {
    const int i=(l+1)%3, k=(l+2)%3;
    const double b=product[k][i]-product[i][k];
    const double disc=b*b+trace*(trace-2.*product[l][l]);
    if (disc<0.) continue;
    // Choose the smallest angle, with a deterministic sign in a tie.
    const double den=b+std::copysign(std::sqrt(disc),b==0. ? trace : b);
    if (std::abs(den)>std::abs(best)) { best=den; axis=l; }
  }
  if (!best) return 0.;
  const double half=-trace/best;
  const double sn=2.*half/(1.+half*half), cm=-half*sn;
  const int i=(axis+1)%3,k=(axis+2)%3;
  for (int j=0;j<8;++j) {
    const double a=.5*(cm*u[i][j]-sn*u[k][j]);
    const double b=.5*(sn*u[i][j]+cm*u[k][j]);
    fields[0][j]+=float(a+b);
    fields[1+axis][j]-=float(a+b);
    fields[1+i][j]+=float(a-b);
    fields[1+k][j]-=float(a-b);
  }
  return trace;
}

// For v=R*T*sum(q)/P and h=sum(h_j*q_j), differentiate T at fixed
// thermodynamic pressure. Use the same species order and NASA branch
// as the archived physical field. The factor R/P is common to all modes.
inline bool volume_gradient(const PdfRecovery<7,4>& gas,const float* state,int n,
                            double t,std::array<double,8>& d) {
  double total=0.,cp=0.;
  for (int j=0;j<7;++j) {
    const auto& row=gas.table[j];
    const auto& b=t>row.split ? row.high : row.low;
    double c=b[4],h=t*b[4]/5.;
    for (int k=4;k>0;--k) {
      h=(b[k-1]/k+h)*t;
      c=c*t+b[k-1];
    }
    const double q=std::max(0.,double(state[n*j]));
    cp+=q*c;
    total+=q;
    d[j]=h+b[5];
  }
  if (!(cp>0. && total>0. && std::isfinite(cp))) return false;
  for (int j=0;j<7;++j) d[j]=t-total*d[j]/cp;
  d[7]=total/(cp*gas.gas_constant);
  return true;
}

}  // namespace hundun::detail::spray_pdf
