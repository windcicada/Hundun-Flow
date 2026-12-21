// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "cantera.hpp"
#include "cantera/kinetics/Kinetics.h"
#include "cantera/kinetics/Reaction.h"
#include "cantera/numerics/FuncEval.h"
#include "cantera/numerics/Integrator.h"
#include "cantera/thermo/ThermoPhase.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>
namespace hundun::chemistry::detail {
// REFERENCE chemsol/ydot: T and rho belong to the beginning of the interval.
// Only the specific mole numbers evolve. The caller closes the final PH state.
class MolarReactor final : public Cantera::FuncEval {
public:
  MolarReactor(Cantera::ThermoPhase& phase, Cantera::Kinetics& kinetics,
               const std::shared_ptr<const MaterialRates>& rates,
               const std::vector<bool>& trials)
      : phase_(phase), kinetics_(kinetics), solver_(Cantera::newIntegrator("CVODE")),
        initial_(phase.nSpecies()), fractions_(phase.nSpecies()), weights_(phase.molecularWeights()), tolerances_(phase.nSpecies()) {
    rates_=rates;
    if (rates_ && rates_->kinetics) {
      inverse_.resize(neq());
      for (std::size_t i=0;i<neq();++i) inverse_[i]=1./weights_[i];
    } else if (rates_) {
      coefficients_.resize(4*rates_->reactions);
      potential_.resize(neq());
      delta_.resize(rates_->reactions);
      dn_.resize(rates_->reactions);
      for (std::size_t i=0;i<dn_.size();++i) {
        const auto r=kinetics_.reaction(i);
        for (const auto& v:r->products) dn_[i]+=v.second;
        for (const auto& v:r->reactants) dn_[i]-=v.second;
      }
      inverse_.resize(neq());
      for (std::size_t i=0;i<neq();++i) inverse_[i]=1./weights_[i];
    } else {
      signed_=trials;
    }
    solver_->setMethod(Cantera::BDF_Method);
    solver_->setLinearSolverType("DENSE");
    solver_->setTolerances(0.,1e-10);
    suppressErrors(true);
  }
  void integrate(double duration,int max_steps,double relative,double absolute,
      bool molar_reference,std::vector<double>& output) {
    // Ordinary PaSR controls are mass-fraction tolerances. Transform each
    // absolute tolerance to the integrated Y/W coordinate; do not replace a
    // user's requested accuracy with REFERENCE's looser molar threshold.
    if(relative!=relative_ || absolute!=absolute_ || molar_reference!=reference_) {
      if(molar_reference)solver_->setTolerances(relative,absolute);
      else {
        for(std::size_t i=0;i<neq();++i)tolerances_[i]=absolute/weights_[i];
        solver_->setTolerances(relative,neq(),tolerances_.data());
      }
      relative_=relative;absolute_=absolute;reference_=molar_reference;
    }
    temperature_=phase_.temperature();density_=phase_.density();
    if (rates_) prepare();
    phase_.getMassFractions(fractions_.data());
    for(std::size_t i=0;i<neq();++i)initial_[i]=fractions_[i]/weights_[i];
    solver_->setMaxSteps(max_steps);
    if(initialized_)solver_->reinitialize(0.,*this);
    else {solver_->initialize(0.,*this);initialized_=true;}
    solver_->integrate(duration);
    for(std::size_t i=0;i<neq();++i)output[i]=solver_->solution(i)*weights_[i];
  }
  // Complete thermochemical queries use the same generated rate definition.
  void production(double* output) {
    if (!rates_) {
      kinetics_.getNetProductionRates(output);
      return;
    }
    prepare();
    phase_.getConcentrations(fractions_.data());
    evaluate(phase_.molarDensity(),output);
  }
  long steps() const {return solver_->solverStats()["steps"].asInt();}
  std::size_t neq() const override {return initial_.size();}
  void getState(double* y) override {std::copy(initial_.begin(),initial_.end(),y);}
  void eval(double,double* y,double* rates,double*) override {
    if (rates_) {
      // Unknowns are kmol/kg. The interval density is fixed even when
      // the total number of moles changes during a Newton trial.
      // Preserve the host phase's Y -> specific moles roundoff. The
      // finite-difference Jacobian is sensitive to trace concentrations.
      // Third bodies use rho / mean molecular weight. Summing the
      // already scaled concentrations changes finite-difference trials.
      double total=0.;
      for (std::size_t i=0;i<neq();++i) {
        const double molar=(y[i]*weights_[i])*inverse_[i];
        total+=molar;
        fractions_[i]=molar*density_;
      }
      evaluate(density_/(1./total),rates);
    } else {
      for(std::size_t i=0;i<neq();++i)
        fractions_[i]=!signed_.empty() && !signed_[i] ? std::max(0.,y[i]*weights_[i]) : y[i]*weights_[i];
      phase_.setMassFractions_NoNorm(fractions_.data());
      phase_.setState_TD(temperature_,density_);
      kinetics_.getNetProductionRates(rates);
    }
    for(std::size_t i=0;i<neq();++i)rates[i]/=density_;
  }
private:
  void prepare() {
    // Use the host's continuous NASA7 law, including its enthalpy offset.
    // For an ideal gas, mu0/RT - log(p/RT) is independent of pressure.
    const double t=phase_.temperature();
    if (rates_->kinetics) {
      temperature_=t;
      return;
    }
    phase_.getStandardChemPotentials(potential_.data());
    kinetics_.getRevReactionDelta(potential_.data(),delta_.data());
    const double inverse_rt=1./phase_.RT();
    const double log_c=std::log(phase_.standardConcentration());
    for (std::size_t i=0;i<delta_.size();++i) delta_[i]=delta_[i]*inverse_rt-dn_[i]*log_c;
    if (rates_->prepare(t,delta_.data(),coefficients_.data()))
      throw std::runtime_error("generated rate constants are not finite");
  }
  void evaluate(double total,double* output) const {
    const int status=rates_->kinetics ?
        rates_->kinetics(temperature_,fractions_.data(),output,total) :
        rates_->evaluate(coefficients_.data(),fractions_.data(),total,output);
    if (status)
      throw std::runtime_error("generated material rate evaluation failed");
  }
  std::shared_ptr<const MaterialRates> rates_;
  std::vector<double> coefficients_,potential_,inverse_,delta_,dn_;
  Cantera::ThermoPhase& phase_;
  Cantera::Kinetics& kinetics_;
  std::unique_ptr<Cantera::Integrator> solver_;
  std::vector<double> initial_,fractions_,weights_,tolerances_;
  double relative_{-1.},absolute_{-1.};
  bool reference_{};
  double temperature_{},density_{};
  bool initialized_{};
  std::vector<bool> signed_;
};
}
