// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace hundun::detail {

// Reference PDF states use specific moles [kmol/kg], followed by signed
// enthalpy [J/kg]. They must not be aliased to a mass-fraction checkpoint.
struct PdfSpecies {
  double split;
  std::array<double, 6> low, high;  // NASA7 enthalpy terms
};

// An optional constant-cp continuation for one species at the lower
// end of a mixture table. Store the change from the low polynomial, so
// ordinary temperatures need no per-species branching or extra table.
struct PdfTangent {
  double edge{};
  std::size_t component{};
  std::array<double,6> shift{};

  template<std::size_t N>
  bool set(const std::array<PdfSpecies,N>& rows,std::size_t slot,double t) noexcept {
    if (slot>=N || !(t>0. && t<rows[slot].split)) return false;
    const auto& c=rows[slot].low;
    double h=t*c[4]/5.,cp=c[4];
    for(int j=4;j>0;--j) {
      h=(c[j-1]/j+h)*t;
      cp=c[j-1]+cp*t;
    }
    if (!(cp>1. && std::isfinite(cp) && std::isfinite(h))) return false;
    edge=t;
    component=slot;
    for (int j=0;j<5;++j) shift[j]=-c[j];
    shift[0]+=cp;
    shift[5]=h-t*cp; // original formation constant cancels
    return true;
  }

  template<class State>
  void apply(const State& q,std::array<double,6>& a) const noexcept {
    const double m=q[component];
    for (std::size_t j=0;j<a.size();++j) a[j]+=m*shift[j];
  }
};

template<std::size_t Species, std::size_t Fields>
struct PdfRecovery {
  static_assert(Species > 0 && Fields > 0);
  using Scalar = std::array<float, Species + 1>;
  using Ensemble = std::array<Scalar, Fields>;

  struct Carrier {
    float density, temperature;
    Scalar mean;
  };

  std::array<PdfSpecies, Species> table;
  double gas_constant;  // J/(kmol K), from the reference mechanism
  double minimum_temperature;
  double maximum_temperature{6000.};
  bool table_only{}; // Reject an infeasible enthalpy instead of replacing it.
  PdfTangent cold{};

  // Save at the moment evaluation, before applying the next inlet update.
  static Scalar moment(const Ensemble& fields) noexcept {
    Scalar mean{};
    for (const auto& field : fields)
      for (std::size_t j=0; j<=Species; ++j) mean[j]+=field[j];
    for (std::size_t j=0; j<Species; ++j)
      mean[j]=std::max(mean[j]/float(Fields), 0.f);
    mean[Species]/=float(Fields);
    return mean;
  }

  // Only after the residual scales have used the incoming field zero.
  static void reset_auxiliary(const Scalar& saved, Scalar& current,
                              Scalar& history) noexcept {
    current=saved;
    history=saved;
  }

  // Regular fluid cells. Return false for the unpaired fallback branches.
  // The thermodynamic inversion is double precision. Field storage, the
  // reciprocals and the ordered ensemble reductions use single precision.
  bool recover(const Ensemble& fields, double pressure, Carrier& out) const noexcept {
    if (!(pressure>0 && gas_constant>0 && minimum_temperature>0)) return false;
    float volume=0, weighted=0;
    for (const auto& field : fields) {
      float rho{}, temperature{};
      if (!invert(field, pressure, rho, temperature)) return false;
      volume+=1.f/rho;
      weighted+=temperature/rho;
    }
    const float rho=float(Fields)/volume;
    const float temperature=rho*weighted/float(Fields);
    if (!(rho>1.e-6f && temperature>0 && std::isfinite(rho) &&
          std::isfinite(temperature))) return false;
    out={rho,temperature,moment(fields)};
    return true;
  }

  // Shared by the per-field refresh and the ensemble recovery.
  template<class State,class Real>
  bool invert(const State& field, double pressure, Real& density,
              Real& temperature) const noexcept {
    std::array<double,Species> q{};
    double total=0;
    for (std::size_t j=0; j<Species; ++j) {
      q[j]=std::max(double(field[j]),0.);
      total+=q[j];
    }
    if (!(total>1.e-30)) return false;
    double lo=minimum_temperature,hi=maximum_temperature;
    double t=table_only ? std::max(300.,lo) : 300.;
    for (unsigned iteration=0; iteration<200; ++iteration) {
      if (!(t>=minimum_temperature && t<=maximum_temperature)) return false;
      std::array<double,6> a{};
      for (std::size_t j=0; j<Species; ++j) {
        const auto& row=table[j];
        const auto& coeff=t>row.split ? row.high : row.low;
        for (std::size_t k=0; k<a.size(); ++k) a[k]+=coeff[k]*q[j];
      }
      if (t<=cold.edge) cold.apply(q,a);
      double h=t*a[4]/5, cp=a[4];
      for (int k=4; k>0; --k) {
        h=(a[k-1]/k+h)*t;
        cp=a[k-1]+cp*t;
      }
      if (!(std::abs(cp)>1.e-60)) return false;
      const double delta=(field[Species]/gas_constant-(h+a[5]))/cp;
      if (table_only) {
        if (!std::isfinite(delta) || cp<=total) return false;
        if (delta<0.) hi=t;
        else lo=t;
        const double trial=t+delta;
        if (trial<lo || trial>hi) {
          const double next=.5*(lo+hi);
          if (next==t) return false;
          t=next;
          continue;
        }
      }
      t+=delta;
      if (std::abs(delta)<=.01) {
        temperature=Real(t);
        density=Real(pressure/(gas_constant*t*total));
        return density>0 && std::isfinite(density) && temperature>0 &&
               std::isfinite(temperature);
      }
    }
    return false;
  }
};

// For fixed specific moles, admissible h has an affine lower bound.
// Project the physical enthalpies only if a transported field crosses it.
// The sum at a cell is invariant, including the acoustic low parts.
template<std::size_t Species,std::size_t Fields>
class PdfEnthalpy {
  using Model=PdfRecovery<Species,Fields>;
  std::array<double,Species> hmin{}; // J/kmol

public:
  struct Transfer {
    unsigned receivers{};
    double gained{}, defect{}, variance{}, change{};
  };

  explicit PdfEnthalpy(const Model& model) noexcept {
    const double t=model.minimum_temperature;
    for (std::size_t k=0;k<Species;++k) {
      const auto& row=model.table[k];
      auto a=t>row.split?row.high:row.low;
      if (t<=model.cold.edge && k==model.cold.component)
        for (int j=0;j<6;++j) a[j]+=model.cold.shift[j];
      double h=t*a[4]/5.;
      for (int j=4;j>0;--j) h=(a[j-1]/j+h)*t;
      hmin[k]=model.gas_constant*(h+a[5]);
    }
  }

  template<class Scalar>
  double minimum(const Scalar& q) const noexcept {
    double bound=0.;
    for (std::size_t j=0;j<Species;++j)
      bound+=std::max(0.,double(q[j]))*hmin[j];
    return bound;
  }

  static double donor_share(const std::array<double,Fields>& slack) noexcept {
    // Euclidean projection: free donors lend equal amounts. When a
    // donor exhausts its slack, recompute the share for the rest.
    double share=0.;
    for (std::size_t pass=0;pass<Fields;++pass) {
      double need=0.;
      unsigned free=0;
      for (double s:slack) {
        if (s<=share) need-=s;
        else ++free;
      }
      if (!free) break;
      const double next=need/free;
      if (next<=share) break;
      share=next;
    }
    return share;
  }

  bool project(typename Model::Ensemble& fields,double* tail,Transfer& budget) const noexcept {
    budget={};
    std::array<double,Fields> slack{};
    bool needed=false;
    for (std::size_t i=0;i<Fields;++i) {
      const auto& q=fields[i];
      double bound=minimum(q);
      // Both the high part used in chemistry and the complete h used
      // in pressure work must be representable at the same composition.
      bound-=std::min(0.,tail[i]);
      slack[i]=bound;
      needed=needed || q[Species]<bound;
    }
    if (!needed) return true;

    double total=0.,mean=0.;
    for (std::size_t i=0;i<Fields;++i) {
      const double h=fields[i][Species];
      // Round inward at the active constraint, not to a new temperature.
      slack[i]=h-std::nextafter(float(slack[i]),std::numeric_limits<float>::infinity());
      if (!std::isfinite(slack[i]) || !std::isfinite(tail[i])) return false;
      total+=slack[i];
      mean+=h+tail[i];
    }
    if (!(total>=0.)) return false;
    mean/=double(Fields);
    const double share=donor_share(slack);
    for (std::size_t i=0;i<Fields;++i) {
      auto& h=fields[i][Species];
      const double before=h+tail[i], move=-std::min(share,slack[i]);
      const double target=double(h)+move;
      h=float(target);
      tail[i]+=target-double(h);
      const double change=h+tail[i]-before;
      budget.gained+=std::max(change,0.);
      budget.receivers+=change>0.;
      budget.defect+=change;
      budget.variance+=(before-mean)*(before-mean)/double(Fields);
      budget.change+=change*(2.*(before-mean)+change)/double(Fields);
    }
    budget.gained/=double(Fields);
    budget.defect/=double(Fields);
    return true;
  }
};

}  // namespace hundun::detail
