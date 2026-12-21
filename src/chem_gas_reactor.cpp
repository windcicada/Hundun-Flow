// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_gas_detail.hpp"
#include <cmath>
#include <stdexcept>

#ifdef HUNDUN_COAST_RUNTIME
#include "chem_dvode_detail.hpp"
#include "chem_roundoff_detail.hpp"
#include <algorithm>
#include <exception>
#include <mutex>
#include <type_traits>
#include <utility>
#endif

namespace hundun::detail {
#ifdef HUNDUN_COAST_RUNTIME
extern "C" std::remove_pointer_t<JlVode::Entry> dvode_;
#endif
namespace {

void check_state(const GasKernel& gas, const GasState& state) {
  if (gas.names.empty() || gas.names.size()!=gas.weights.size() ||
      state.y.size()!=gas.names.size() ||
      !(std::isfinite(state.p) && state.p>0. &&
        std::isfinite(state.t) && state.t>0. && state.t>=gas.t_min && state.t<=gas.t_max &&
        std::isfinite(gas.gas_constant) && gas.gas_constant>0.))
    throw std::invalid_argument("invalid gas dimensions, pressure or temperature range");
  long double sum=0.;
  for (std::size_t k=0;k<state.y.size();++k) {
    if (!(std::isfinite(gas.weights[k]) && gas.weights[k]>0. &&
          state.y[k]>=0. && state.y[k]<=1.))
      throw std::invalid_argument("invalid molecular weight or mass fraction of "+gas.names[k]);
    sum+=state.y[k];
  }
  if (std::abs(sum-1.L)>2.e-12L)
    throw std::invalid_argument("gas mass fractions must sum to one");
}

// Homogeneous ideal gas at fixed p. The integrated variables are [Y, T].
// h includes formation enthalpy, so adiabatic closure requires
// cp_mix dT/dt = -sum(h_k dY_k/dt), with no additional heat source.
struct Reactor {
  const GasKernel& gas;
  double pressure;
  std::vector<double> y, wdot, cp, h;
  explicit Reactor(const GasKernel& kernel, const GasState& state)
      : gas(kernel), pressure(state.p), y(state.y), wdot(y.size()), cp(y.size()), h(y.size()) {}

  void evaluate(double t, double* derivative) {
    if (!(std::isfinite(t) && t>=gas.t_min && t<=gas.t_max))
      throw std::domain_error("gas reactor trial temperature outside mechanism range");
    gas.evaluate(t,pressure,y,wdot,cp,h);
    if (wdot.size()!=y.size() || cp.size()!=y.size() || h.size()!=y.size())
      throw std::runtime_error("gas kernel output size mismatch");
    double capacity=0., moles=0.;
    for (std::size_t k=0;k<y.size();++k) {
      if (!(std::isfinite(cp[k]) && std::isfinite(h[k]) && std::isfinite(wdot[k])))
        throw std::runtime_error("nonfinite gas rates or thermodynamics for "+gas.names[k]);
      capacity+=y[k]*cp[k];
      moles+=y[k]/gas.weights[k];
    }
    const double volume=gas.gas_constant*t*moles/pressure;  // m^3/kg
    if (!(std::isfinite(capacity) && capacity>0. && std::isfinite(volume) && volume>0.))
      throw std::runtime_error("invalid gas heat capacity or specific volume");
    if (!derivative) return;
    double heat=0.;
    for (std::size_t k=0;k<y.size();++k) {
      derivative[k]=volume*gas.weights[k]*wdot[k];
      heat-=h[k]*derivative[k];
    }
    derivative[y.size()]=heat/capacity;
    if (!std::isfinite(derivative[y.size()]))
      throw std::runtime_error("nonfinite gas temperature derivative");
  }
};

#ifdef HUNDUN_COAST_RUNTIME
struct Session {
  Reactor& reactor;
  std::exception_ptr error{};
};
thread_local Session* current=nullptr;

void rhs(int* n, double*, double* trial, double* derivative, double*, int*) noexcept {
  // Never unwind through the Fortran solver. Discard the entire interval on
  // a provider error, even if the solver later returns a successful status.
  if (!current->error) try {
    auto& reactor=current->reactor;
    double sum=0.;
    for (std::size_t k=0;k<reactor.y.size();++k) {
      if (!std::isfinite(trial[k])) throw std::domain_error("nonfinite DVODE iterate");
      // A Newton iterate can pass through zero. Only the rate evaluation
      // sees this admissible copy. Never change the integrator's iterate.
      reactor.y[k]=std::max(0.,trial[k]);
      sum+=reactor.y[k];
    }
    if (!(sum>0. && std::isfinite(sum))) throw std::domain_error("empty DVODE composition");
    for (double& value:reactor.y) value/=sum;
    reactor.evaluate(trial[reactor.y.size()],derivative);
    return;
  } catch (...) {
    current->error=std::current_exception();
  }
  std::fill_n(derivative,*n,0.);
}
void unused_jacobian() noexcept {}
#endif
}  // namespace

static GasWork integrate(const GasKernel& gas, GasState& state, double dt, double atol) {
  if (!(std::isfinite(dt) && dt>=0.)) throw std::invalid_argument("invalid gas duration");
  check_state(gas,state);
  Reactor reactor(gas,state);
  reactor.evaluate(state.t,nullptr);
  if (dt==0.) return {};
#ifndef HUNDUN_COAST_RUNTIME
  throw std::runtime_error("positive gas duration requires a build with DVODE");
#else
  // Dense BDF with internally differenced Jacobian, 32-bit Fortran integers.
  const std::size_t count=state.y.size()+1;
  if (count>32765) throw std::length_error("gas mechanism exceeds dense DVODE workspace");
  int n=static_cast<int>(count), lrw=22+9*n+2*n*n, liw=30+n;
  std::vector<double> work(lrw);
  std::vector<int> iwork(liw);
  constexpr double kSpeciesTolerance=1.e-18;
  std::vector<double> absolute(count,atol);
  absolute.back()=1.e-8;  // K
  double relative=1.e-10, time=0., user=0.;
  int tolerance=2, task=4, status=1, options=1, method=22, index=0;
  work[0]=dt;  // TCRIT prevents evaluating outside the requested interval.
  iwork[5]=100000;
  auto trial=state.y;
  trial.push_back(state.t);
  Session session{reactor};
  if (current) throw std::logic_error("nested gas integration");
  {
    // DVODE keeps process-wide COMMON storage. As in the JL4 path, execute
    // one session per MPI process and do not overlap another reactor type.
    static std::mutex mutex;
    std::lock_guard<std::mutex> lock(mutex);
    current=&session;
    dvode_(rhs,&n,trial.data(),&time,&dt,&tolerance,&relative,absolute.data(),
           &task,&status,&options,work.data(),&lrw,iwork.data(),&liw,
           unused_jacobian,&method,&user,&index);
    current=nullptr;
  }
  if (session.error) std::rethrow_exception(session.error);
  if (status!=2 || time!=dt || iwork[10]<=0)
    throw std::runtime_error("gas DVODE failed, ISTATE="+std::to_string(status));
  const double final_t=trial.back();
  trial.pop_back();
  if (!chemistry::detail::bound_chemistry_roundoff(trial,kSpeciesTolerance)) {
    // Trace intermediates can be exhausted during ignition. Reject that
    // endpoint and repeat from the untouched state with tighter error control.
    if (atol<kSpeciesTolerance)
      throw std::runtime_error("gas endpoint exceeds species roundoff budget after refinement");
    auto retry=integrate(gas,state,dt,1.e-20);
    retry.steps+=iwork[10];
    retry.calls+=iwork[11];
    retry.jacobians+=iwork[12];
    ++retry.retries;
    return retry;
  }
  GasState accepted{final_t,state.p,std::move(trial)};
  check_state(gas,accepted);
  reactor.y=accepted.y;
  reactor.evaluate(accepted.t,nullptr);
  state=std::move(accepted);
  return {iwork[10],iwork[11],iwork[12]};
#endif
}

GasWork advance_gas(const GasKernel& gas, GasState& state, double dt) {
  return integrate(gas,state,dt,1.e-18);
}
}  // namespace hundun::detail
