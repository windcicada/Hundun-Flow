// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_acoustic_detail.hpp"
#include "flow_pressure_stage_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace hundun::detail {
namespace {
using P=LevelProjection;
using Index=ax::IntVect;
constexpr Status rejected{StatusCode::rejected_step,896U};

// Outward divergence with a minus sign. The physical face flux already
// contains the pressure work. Its integral uses the actual fine area.
double rate_at(const ax::Geometry& g,const ax::Array4<const double>* f,Index i,int k) {
  double value{};
  for(int d=0;d<3;++d) if(g.Domain().length(d)>1)
    value+=(f[d](i,k)-f[d](i+Index::TheDimensionVector(d),k))/g.CellSize(d);
  return value;
}
} // namespace

// The pressure unknown is independent of the temporary EOS value until
// convergence. Hold both at the same stage as velocity and material.
bool GasHierarchy::pressure_state(bool initial) {
  int failed{};
  const auto ns=std::size_t(width-5);
  for(int l=0;l<=finestLevel();++l) {
    auto& p=levels[l].projection;
    const auto& u=levels[l].stage(1);
    for(ax::MFIter m(u);m.isValid();++m) {
      const auto data=u.const_array(m);
      const auto a=p.field.array(m);
      const auto active=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        GasRecovery q{};
        if(ns) q.primitive.fractions={scratch.data()+ns,ns};
        if(!input.gas.recover(cell(data,i,{scratch.data(),ns}),q)) {failed=1;break;}
        if(initial || (l<finestLevel() && !active(i))) a(i,P::pressure)=q.primitive.pressure_pa;
        a(i,P::rho)=data(i,0);
        a(i,P::sound)=q.sound_speed;
        a(i,P::eos)=q.primitive.pressure_pa;
        a(i,P::gamma)=q.gamma;
        a(i,P::temperature)=q.primitive.temperature_k;
        // A recovered composition can differ after thermal closure.
        // Decode these rare states again, including their composition.
        for(std::size_t k=0;k<ns;++k)
          if(q.primitive.fractions.data[k]!=data(i,5+int(k))/data(i,0)) {
            a(i,P::temperature)=0.;
            break;
          }
        for(int d=0;d<3;++d) a(i,P::velocity+d)=data(i,1+d)/data(i,0);
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failed);
  if(failed) return false;
  pressure_halo(P::pressure,P::acceleration);
  if(!pressure_faces(0.,true)) return false;
  // For this collocated mesh subtract the interpolated cell acceleration
  // from the compact acceleration. Linear normal pressure is not diffused.
  for(int l=0;l<=finestLevel();++l) {
    auto& p=levels[l].projection;
    const auto& g=Geom(l);
    for(ax::MFIter m(p.field);m.isValid();++m) {
      const auto a=p.field.array(m);
      for(int d=0;d<3;++d) if(g.Domain().length(d)>1) {
        const auto f=p.face[d].const_array(m);
        const auto e=Index::TheDimensionVector(d);
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          const auto i=it();
          a(i,P::acceleration+d)=(f(i,P::traction)-f(i+e,P::traction))/(a(i,P::rho)*g.CellSize(d));
        }
      }
    }
  }
  pressure_halo(P::acceleration,3);
  for(int l=0;l<=finestLevel();++l) {
    auto& p=levels[l].projection;
    const auto& g=Geom(l);
    for(ax::MFIter m(p.field);m.isValid();++m) {
      const auto a=p.field.const_array(m);
      const auto mask=l?levels[l].support.const_array(m):ax::Array4<const int>{};
      for(int d=0;d<3;++d) if(g.Domain().length(d)>1) {
        const auto e=Index::TheDimensionVector(d);
        const auto f=p.face[d].array(m);
        const auto own=levels[l].owner[d]->const_array(m);
        for(ax::BoxIterator it(ax::surroundingNodes(m.validbox(),d));it.ok();++it) {
          const auto j=it(),i=j-e;
          if(!own(j) || (!g.isPeriodic(d) && (j[d]==0 || j[d]==g.Domain().length(d)))) continue;
          const double dl=l && !mask(i)?refRatio(0)[d]:1.;
          const double dr=l && !mask(j)?refRatio(0)[d]:1.;
          const auto v=[&](Index t) {
            return a(t,P::velocity+d)-f(j,P::tau)*a(t,P::acceleration+d);
          };
          f(j,P::speed)+=(dr*v(i)+dl*v(j))/(dl+dr);
        }
      }
    }
  }
  return true;
}

// Build the next immutable stage base from the accepted rates, never
// from a differenced or partially converged state.
void GasHierarchy::pressure_base(unsigned next,double dt) {
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    auto& p=level.projection;
    for(ax::MFIter m(p.base);m.isValid();++m) {
      const auto first=p.first.array(m),base=p.base.array(m);
      const auto start=level.stage(0).const_array(m);
      ax::Array4<const double> f[3];
      for(int d=0;d<3;++d) f[d]=level.flux[d].const_array(m);
      const auto active=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if(l<finestLevel() && !active(i)) continue;
        for(int k=0;k<columns;++k) {
          const auto rate=rate_at(Geom(l),f,i,k);
          if(next==1) first(i,k)=rate;
          base(i,k)=ark::known(next,start(i,k),dt,first(i,k),0.,rate,0.);
        }
      }
    }
  }
}

bool GasHierarchy::pressure_trial(unsigned s,double dt) {
  auto& step=run.step;
  const auto ns=std::size_t(width-5);
  const int begin=sample_begin(),end=begin+input.amr.pdf.fields*(width-4);
  const double h=dt*ark::diagonal(s);
  double peak[6]{};
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    auto& p=level.projection;
    const auto& g=Geom(l);
    const double volume=g.CellSize(0)*g.CellSize(1)*g.CellSize(2);
    for(ax::MFIter m(p.base);m.isValid();++m) {
      const auto base=p.base.const_array(m),a=p.field.const_array(m);
      const auto r=p.rows.array(m),u=level.stage(1).array(m);
      const auto active=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      ax::Array4<const double> f[3];
      for(int d=0;d<3;++d) f[d]=level.flux[d].const_array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if(l<finestLevel() && !active(i)) continue;
        const double rho=a(i,P::rho),c=a(i,P::sound),pressure=a(i,P::pressure);
        double momentum{},velocity{};
        for(int k=0;k<columns;++k) {
          const double rate=rate_at(g,f,i,k);
          const double next=base(i,k)+h*rate;
          const double du=next-u(i,k);
          if(k==0)
            peak[3]=std::max(peak[3],std::abs(volume*((next-base(i,k))/h-rate)));
          if(k>=1 && k<=3) momentum+=du*du;
          else {
            // Each realization stores independent partial densities
            // followed by an energy density. Root votes follow all fields.
            const bool energy=k==4 || (k>=width && k<begin) ||
              (k>=begin && k<end && (k-begin)%(width-4)==width-5);
            const double scale=energy?std::max(pressure,std::abs(u(i,k))):rho;
            peak[2]=std::max(peak[2],std::abs(du)/scale);
          }
          u(i,k)=next;
        }
        GasRecovery q{};
        if(ns) q.primitive.fractions={scratch.data()+ns,ns};
        if(!input.gas.recover(cell(u,i,{scratch.data(),ns}),q)) {
          ++step.failed_cells;
          peak[0]=std::numeric_limits<double>::infinity();
          continue;
        }
        for(int d=0;d<3;++d) {
          const double dv=u(i,1+d)/u(i,0)-a(i,P::velocity+d);
          velocity+=dv*dv;
        }
        const double defect=q.primitive.pressure_pa-pressure;
        r(i,P::storage)=volume/(rho*c*c);
        r(i,P::rhs)=r(i,P::storage)*defect;
        peak[0]=std::max(peak[0],PressureStage{pressure}.relative(defect));
        peak[1]=std::max(peak[1],std::sqrt(velocity)/c);
        peak[2]=std::max(peak[2],std::sqrt(momentum)/(rho*c));
        if(input.control.resolve_frequency_hz>0.)
          peak[5]=std::max(peak[5],dt*gas_rate(tuple(g.Domain().size()),spacing(g),
                                                 q.primitive.velocity,0.));
        peak[4]=std::max(peak[4],dt*gas_rate(tuple(g.Domain().size()),spacing(g),
                                                 q.primitive.velocity,q.sound_speed));
      }
    }
  }
  const auto t=MPI_Wtime();
  ax::ParallelDescriptor::ReduceRealMax(peak,input.control.resolve_frequency_hz>0.?6:5);
  reduction(t);
  step.pressure_error=peak[0];
  step.predictor_error=peak[1];
  step.conserved_error=peak[2];
  step.continuity_kg_s=peak[3];
  step.peak_cfl=std::max(step.peak_cfl,peak[4]);
  const PressureWindow window{input.control.resolve_frequency_hz};
  pressure_cfl=std::max(pressure_cfl,peak[5]+dt*pressure_rates[3]);
  return std::isfinite(peak[0]) && window.wave_ok(step.peak_cfl) && pressure_cfl<=1. &&
         (!finestLevel() || average(1));
}

bool GasHierarchy::pressure_transport(double dt,int section,double& crossed) {
  auto& step=run.step;
  const auto start=input.control.time_s;
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    ax::MultiFab::Copy(level.stage(1),level.stage(0),0,0,columns,0);
    level.bad.setVal(0);
  }
  pressure_linear=pressure_cfl=0.;
  step.pressure_error=step.predictor_error=step.conserved_error=step.continuity_kg_s=0.;
  double eos{},velocity{},state{},continuity{};
  for(unsigned s=0;s<3;++s) {
    const double h=dt*ark::diagonal(s);
    const GasStage clock{start+dt*ark::abscissa(s),dt,1.,ark::weight(s)};
    bool initial=true;
    const auto sweeps=step.pressure_updates,iterations=step.pressure_iterations;
    const auto evaluate=[&]()->Status {
      for(double& x:pressure_rates) x=0.;
      // Test the full wave plus diffusion bound on the same decoded
      // traces as the flux. No stage is accepted before the global check.
      for(int l=0;l<=finestLevel();++l) fill(l,1,clock.time_s);
      if(!pressure_state(initial)) return rejected;
      initial=false;
      for(int l=0;l<=finestLevel();++l) if(!faces(l,1,false,clock)) return rejected;
      if(finestLevel()) match_fluxes();
      if(s && !pressure_trial(s,dt)) return rejected;
      return {};
    };
    const auto result=s?pressure_sweeps(step,rejected,evaluate,[&]()->Status {
      return pressure_solve(h)?Status{}:rejected;
    }):evaluate();
    if(run.trace && !run.rank)
      std::printf("AMR pressure stage=%u levels=%d accepted=%d updates=%u cg=%u "
                  "linear=%.9g eos=%.9g velocity=%.9g state=%.9g continuity_kg_s=%.9g\n",
                  s,finestLevel()+1,int(bool(result)),step.pressure_updates-sweeps,
                  step.pressure_iterations-iterations,pressure_linear,step.pressure_error,
                  step.predictor_error,step.conserved_error,step.continuity_kg_s);
    if(!result) return false;
    if(s<2) pressure_base(s+1,dt);
    for(int l=0;l<=finestLevel();++l) integrate(l,clock);
    if(section>=0) crossed+=clock.integral_s()*periodic_rate(section);
    eos=std::max(eos,step.pressure_error);
    velocity=std::max(velocity,step.predictor_error);
    state=std::max(state,step.conserved_error);
    continuity=std::max(continuity,step.continuity_kg_s);
  }
  step.pressure_error=eos;
  step.predictor_error=velocity;
  step.conserved_error=state;
  step.continuity_kg_s=continuity;
  if(run.trace && !run.rank && input.control.resolve_frequency_hz>0.)
    std::printf("AMR pressure_transport full_cfl=%.17g stage_cfl=%.17g transport_cfl=%.17g "
                "halvings=%u\n",step.peak_cfl,ark::gamma_ark*step.peak_cfl,pressure_cfl,step.halvings);
  return true;
}

} // namespace hundun::detail
