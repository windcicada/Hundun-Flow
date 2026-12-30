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

// Only leaf trials that survive unchanged until the next pressure sweep
// can reuse the EOS. Hybrid relaxation and material prediction can edit U.
bool retain_trial(const GasCase& input) {
  return !input.amr.hybrid && !input.amr.thermal_moment;
}

void record_thermo(ax::Array4<double> a,ax::Array4<const double> data,Index i,
                   const GasRecovery& q,std::size_t ns) {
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
}

// Outward divergence with a minus sign. The physical face flux already
// contains the pressure work. Its integral uses the actual fine area.
double rate_at(const ax::Geometry& g,const ax::Array4<const double>* f,Index i,int k) {
  double value{};
  for(int d=0;d<3;++d) if(g.Domain().length(d)>1)
    value+=(f[d](i,k)-f[d](i+Index::TheDimensionVector(d),k))/g.CellSize(d);
  return value;
}
// The two jump sensors are nonnegative surface integrals. All other
// entries are advective fluxes with one oriented sign on a shared face.
double image_rate(const ax::Geometry& g,const ax::Array4<const double>* f,Index i,int r,int k) {
  if(k!=material_jump && k!=pressure_jump) return rate_at(g,f,i,r+k);
  double value{};
  for(int d=0;d<3;++d) if(g.Domain().length(d)>1)
    value+=(f[d](i,r+k)+f[d](i+Index::TheDimensionVector(d),r+k))/g.CellSize(d);
  return value;
}

// The implicit material predictor is resolved in carrier units. An
// increment invisible in the complementary density can otherwise hop
// one cell per Picard sweep and drive the next outgoing trace negative.
// Lag only that correction at the immutable stage base. The actual
// residual and accepted state below always use the full signed flux.
void material_guess(GasLevel& level,int width,const ax::iMultiFab* mask) {
  auto& state=level.stage(1);
  for(ax::MFIter m(state);m.isValid();++m) {
    const auto b=level.projection.base.const_array(m);
    const auto a=state.array(m);
    const auto leaf=mask?mask->const_array(m):ax::Array4<const int>{};
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const auto i=it();
      if(mask && !leaf(i)) continue;
      for(int k=5;k<width;++k) {
        const double prior=b(i,k);
        if(prior>=0. && a(i,0)-a(i,k)==a(i,0)-prior) a(i,k)=prior;
      }
    }
  }
}
} // namespace

// The pressure unknown is independent of the temporary EOS value until
// convergence. Hold both at the same stage as velocity and material.
bool GasHierarchy::pressure_state(bool initial,double h,double impulse_dt) {
  int failed{};
  const auto ns=std::size_t(width-5);
  for(int l=0;l<=finestLevel();++l) {
    auto& p=levels[l].projection;
    const auto& u=levels[l].stage(1);
    const auto dx=Geom(l).CellSize();
    const double volume=dx[0]*dx[1]*dx[2];
    for(ax::MFIter m(u);m.isValid();++m) {
      const auto row=p.rows.array(m);
      const auto data=u.const_array(m);
      const auto a=p.field.array(m);
      const auto active=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        // Invalid gas still fails recovery. Only geometry can leave the
        // pressure workspace empty. Never change the dry storage in U.
        if(!input.fluid_marker.empty() && solid(l,i)) {
          a(i,P::rho)=0.;
          continue;
        }
        double sound;
        if(!initial && retain_trial(input) && (l==finestLevel() || active(i))) {
          sound=row(i,P::trial_sound);
        } else {
          GasRecovery q{};
          if(ns) q.primitive.fractions={scratch.data()+ns,ns};
          if(!input.gas.recover(cell(data,i,{scratch.data(),ns},input.amr.thermal_moment),q)) {
            failed=1;
            break;
          }
          if(initial || (l<finestLevel() && !active(i))) a(i,P::pressure)=q.primitive.pressure_pa;
          sound=q.sound_speed;
          record_thermo(a,data,i,q,ns);
        }
        // The last conservative trial already contains the old pressure
        // impulse. Remove it with the density used for that acceleration,
        // before changing rho or exchanging the provisional velocity.
        for(int d=0;d<3;++d) {
          double momentum=data(i,1+d);
          if(impulse_dt && Geom(l).Domain().length(d)>1)
            momentum-=impulse_dt*a(i,P::rho)*a(i,P::acceleration+d);
          a(i,P::velocity+d)=momentum/data(i,0);
        }
        a(i,P::rho)=data(i,0);
        a(i,P::sound)=sound;
        row(i,P::storage)=volume/(data(i,0)*sound*sound);
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failed);
  if(failed) return false;
  pressure_halo(P::pressure,P::acceleration);
  opening_wave=opening_gap=0.;
  if(!pressure_faces(h,initial?PressurePass::first:PressurePass::repeat)) return false;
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
          if(!a(i,P::rho)) continue;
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
          // Physical faces have their own momentum balance and no compact correction.
          if(!own(j) || !f(j,P::tau)) continue;
          const double dl=l && !mask(i)?refRatio(0)[d]:1.;
          const double dr=l && !mask(j)?refRatio(0)[d]:1.;
          const auto v=[&](Index t) {
            // Restore the new pressure force exactly once. The spatial
            // pressure filter still subtracts its own cell acceleration.
            return a(t,P::velocity+d)+(impulse_dt-f(j,P::tau))*a(t,P::acceleration+d);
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
      const auto raw=input.amr.thermal_moment?level.thermal.array(m):ax::Array4<double>{};
      ax::Array4<const double> f[3];
      for(int d=0;d<3;++d) f[d]=level.flux[d].const_array(m);
      const auto active=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if((l<finestLevel() && !active(i)) || (!input.fluid_marker.empty() && solid(l,i))) continue;
        const auto known=[&](int k,double value,double rate) {
          if(next==1) first(i,k)=rate;
          base(i,k)=ark::known(next,value,dt,first(i,k),0.,rate,0.);
        };
        const auto& g=Geom(l);
        for(int k=0;k<columns;++k)
          if(!input.amr.thermal_moment || k!=width) known(k,start(i,k),rate_at(g,f,i,k));
        if(!input.amr.thermal_moment) continue;

        // stage(1) also holds the initial Riemann states. Keep the accepted
        // step-start EOS values across the two subsequent nonlinear solves.
        if(next==1) {
          raw(i,start_pressure)=raw(i,current_pressure);
          raw(i,start_last)=raw(i,current_last);
        }
        const int r=remap_begin();
        auto image=[&](int k,double value) {known(r+k,value,image_rate(g,f,i,r,k));};
        image(carried_internal,internal_density(start,i));
        image(carried_pressure,raw(i,start_pressure));
        image(carried_last,raw(i,start_last));
        image(carried_extra,start(i,width));
        image(material_jump,0.);
        image(pressure_jump,0.);
        if(input.grid.transport)
          for(int k=5;k<width;++k) image(thermal_flux_slots+k-5,start(i,k));
      }
    }
  }
}

bool GasHierarchy::pressure_trial(unsigned s,double dt,double impulse_dt) {
  auto& step=run.step;
  const auto ns=std::size_t(width-5);
  const int begin=sample_begin(),end=begin+input.amr.pdf.fields*(width-4);
  const double h=dt*ark::diagonal(s);
  double peak[6]{};
  peak[1]=opening_gap;
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    auto& p=level.projection;
    const auto& g=Geom(l);
    const double volume=g.CellSize(0)*g.CellSize(1)*g.CellSize(2);
    for(ax::MFIter m(p.base);m.isValid();++m) {
      const auto base=p.base.const_array(m);
      const auto a=p.field.array(m);
      const auto r=p.rows.array(m),u=level.stage(1).array(m);
      const auto old=input.amr.hybrid?level.stage(2).array(m):ax::Array4<double>{};
      const auto active=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      ax::Array4<const double> f[3];
      for(int d=0;d<3;++d) f[d]=level.flux[d].const_array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if((l<finestLevel() && !active(i)) || (!input.fluid_marker.empty() && solid(l,i))) continue;
        const double rho=a(i,P::rho),c=a(i,P::sound),pressure=a(i,P::pressure);
        double momentum{},velocity{},forecast{};
        const double before[]{u(i,1)/rho,u(i,2)/rho,u(i,3)/rho};
        for(int k=0;k<columns;++k) {
          if(input.amr.hybrid) old(i,k)=u(i,k);
          if(input.amr.thermal_moment && k==width) continue;
          const double rate=rate_at(g,f,i,k);
          const double next=base(i,k)+h*rate;
          const double du=next-u(i,k);
          if(k==0)
            peak[3]=std::max(peak[3],std::abs(volume*((next-base(i,k))/h-rate)));
          if(k>=1 && k<=3) momentum+=du*du;
          else {
            // Each realization stores independent partial densities
            // followed by an energy density. Root votes follow all fields.
            const bool energy=k==4 ||
              (k>=begin && k<end && (k-begin)%(width-4)==width-5);
            const double scale=energy?std::max(pressure,std::abs(u(i,k))):rho;
            peak[2]=std::max(peak[2],std::abs(du)/scale);
          }
          u(i,k)=next;
        }
        if(input.amr.thermal_moment) {
          // Remap the advective image only. The conservative trial has
          // already received pressure work, diffusive species and heat.
          const int at=remap_begin();
          auto image=[&](int k) {return base(i,at+k)+h*image_rate(g,f,i,at,k);};
          const double last=image(carried_last);
          double mixed{};
          Span<double> shift{};
          if(input.grid.transport && ns) shift={scratch.data()+2*ns,ns};
          for(int k=5;k<width;++k) {
            scratch[k-5]=u(i,k)/u(i,0);
            if(shift.size) shift.data[k-5]=image(thermal_flux_slots+k-5)-u(i,k);
          }
          if((!shift.size && !(last>=0.)) ||
             !thermal_difference(u(i,0),{scratch.data(),ns},image(carried_pressure),
                                 image(carried_internal),mixed,{shift.data,shift.size})) {
            if(run.trace && std::isfinite(peak[0])) {
              const int k=ns?int(std::min_element(scratch.begin(),scratch.begin()+ns)-scratch.begin()):0;
              std::fprintf(stderr,"AMR pressure_image_reject stage=%u lev=%d i=%d,%d,%d rho=%.17g "
                "pi=%.17g last=%.17g min_k=%d Y=%.17g base=%.17g delta=%.17g\n",s,l,i[0],i[1],i[2],
                u(i,0),image(carried_pressure),last,k,ns?scratch[k]:0.,ns?base(i,k+5):0.,
                ns?h*rate_at(g,f,i,k+5):0.);
            }
            ++step.failed_cells;
            peak[0]=std::numeric_limits<double>::infinity();
            continue;
          }
          const ThermalJump jump{image(material_jump),image(pressure_jump)};
          const double moment=ThermalJump::blend(jump.share(),image(carried_extra),mixed);
          peak[2]=std::max(peak[2],std::abs(moment-u(i,width))/std::max(pressure,std::abs(u(i,width))));
          u(i,width)=moment;
        }
        GasRecovery q{};
        if(ns) q.primitive.fractions={scratch.data()+ns,ns};
        if(!input.gas.recover(cell(u,i,{scratch.data(),ns},input.amr.thermal_moment),q)) {
          if(run.trace && std::isfinite(peak[0]))
            std::fprintf(stderr,"AMR pressure_eos_reject stage=%u lev=%d i=%d,%d,%d rho=%.17g E=%.17g\n",
                         s,l,i[0],i[1],i[2],u(i,0),u(i,4));
          ++step.failed_cells;
          peak[0]=std::numeric_limits<double>::infinity();
          continue;
        }
        for(int d=0;d<3;++d) {
          const double v=u(i,1+d)/u(i,0);
          const double dv=v-before[d];
          velocity+=dv*dv;
          if(impulse_dt && g.Domain().length(d)>1) {
            const double gap=v-(a(i,P::velocity+d)+impulse_dt*a(i,P::acceleration+d));
            forecast+=gap*gap;
          }
        }
        if(retain_trial(input)) {
          // Keep the old sound speed and density for this frozen Schur solve.
          r(i,P::trial_sound)=q.sound_speed;
          record_thermo(a,u,i,q,ns);
        }
        const double defect=q.primitive.pressure_pa-pressure;
        // An open boundary can add impedance to the operator, not to the EOS defect.
        r(i,P::rhs)=volume/(rho*c*c)*defect;
        peak[0]=std::max(peak[0],PressureStage{pressure}.relative(defect));
        peak[1]=std::max(peak[1],std::sqrt(std::max(velocity,forecast))/c);
        peak[2]=std::max(peak[2],std::sqrt(momentum)/(rho*c));
        if(input.pressure_window().staged_waves())
          peak[5]=std::max(peak[5],dt*gas_rate(tuple(g.Domain().size()),spacing(g),
                                                 q.primitive.velocity,0.));
        peak[4]=std::max(peak[4],dt*gas_rate(tuple(g.Domain().size()),spacing(g),
                                                 q.primitive.velocity,q.sound_speed));
      }
    }
  }
  const auto t=MPI_Wtime();
  ax::ParallelDescriptor::ReduceRealMax(peak,input.pressure_window().staged_waves()?6:5);
  reduction(t);
  step.pressure_error=peak[0];
  step.predictor_error=peak[1];
  step.conserved_error=peak[2];
  step.continuity_kg_s=peak[3];
  step.peak_cfl=std::max(step.peak_cfl,peak[4]);
  const auto window=input.pressure_window();
  pressure_cfl=std::max(pressure_cfl,peak[5]+dt*pressure_rates[3]);
  return std::isfinite(peak[0]) && window.wave_ok(step.peak_cfl) && pressure_cfl<=1. &&
         (input.amr.hybrid || !finestLevel() || average(1));
}

// A scalar upwind row has diagonal 1+h |a|/dx, absent in the frozen
// acoustic preconditioner. Use the fan bound for the *next guess* only.
// The spare RK state holds the previous iterate. A converged trial always
// commits the unrelaxed conservative update, never this intermediate state.
void GasHierarchy::pressure_guess(double h) {
  // Only the wave part adds the upwind acoustic diagonal. Use a common
  // upper bound for it across levels, independent of the full CFL guard.
  if(fan_weight==0.) return;
  const double courant=h*fan_weight*(pressure_rates[0]+pressure_rates[1]+pressure_rates[2]);
  const double keep=courant/(1.+courant);
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    auto& p=level.projection;
    for(ax::MFIter m(p.field);m.isValid();++m) {
      const auto wet=l<finestLevel()?leaf.const_array(m):ax::Array4<const int>{};
      const auto r=p.rows.const_array(m);
      const auto a=p.field.array(m);
      const auto old=level.stage(2).const_array(m);
      const auto u=level.stage(1).array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if((l<finestLevel() && !wet(i)) || !a(i,P::rho)) continue;
        a(i,P::pressure)-=keep*r(i,P::increment);
        for(int k=0;k<columns;++k) u(i,k)+=keep*(old(i,k)-u(i,k));
      }
    }
  }
}

// The source can change the local acoustic and material speeds. Stage 3
// contains the post-deposition or post-chemistry trial, including parents.
// Inspect it before swapping state or advancing the regrid/observer clock.
bool GasHierarchy::pressure_endpoint(double dt,double time,const char* source) {
  const auto window=input.pressure_window();
  double wave=ceiling(3,time);
  double transport=limits[0].advection_diffusion;
  if(finestLevel()) transport=std::max(transport,limits[1].advection_diffusion);
  if(!opening_bound(wave,transport,PressurePass::endpoint)) return false;
  auto& step=run.step;
  step.peak_cfl=std::max(step.peak_cfl,dt*wave);
  pressure_cfl=std::max(pressure_cfl,dt*transport);
  const bool ok=window.wave_ok(step.peak_cfl) && window.stable(dt,transport);
  if(run.trace && !run.rank)
    std::printf("AMR pressure_endpoint dt=%.17g full_cfl=%.9g transport_cfl=%.9g accepted=%d "
                "source=%s stage_cfl=%.9g\n",dt,dt*wave,dt*transport,int(ok),source,
                ark::gamma_ark*dt*wave);
  return ok;
}

bool GasHierarchy::pressure_transport(double dt,int section,double& crossed) {
  auto& step=run.step;
  const auto start=input.control.time_s;
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    ax::MultiFab::Copy(level.stage(1),level.stage(0),0,0,columns,0);
    level.bad.setVal(0);
  }
  step.linear={};
  pressure_cfl=0.;
  step.pressure_error=step.predictor_error=step.conserved_error=step.continuity_kg_s=0.;
  double eos{},velocity{},state{},continuity{};
  double diffusion{};
  for(unsigned s=0;s<3;++s) {
    const double h=dt*ark::diagonal(s);
    const GasStage clock{start+dt*ark::abscissa(s),dt,1.,ark::weight(s)};
    bool initial=true;
    const auto sweeps=step.pressure_updates,iterations=step.pressure_iterations;
    // Start the implicit stage from the preceding complete face flux.
    // Follow each subsequent refresh with one pressure-only correction.
    // Near convergence (or on the last sweep) always refresh the flux.
    unsigned inner{},available=2;
    const auto evaluate=[&]()->PressureTrial {
      const double error=std::max({step.pressure_error,step.predictor_error,step.conserved_error});
      const auto pass=step.pressure_updates-sweeps;
      const bool predict=input.amr.nested && s && available && pass<pressure_sweep_limit &&
                         (initial || error>100.*pressure_sweep_tolerance);
      for(double& x:pressure_rates) x=0.;
      opening_samples.fill(0.);
      opening_energy.fill(0.);
      fan_weight=0.;
      for(auto& n:fan_counts) n=0;
      // Test the full wave plus diffusion bound on the same decoded
      // traces as the flux. No stage is accepted before the global check.
      // Restrict the actual next iterate after the wave diagonal update.
      if(!initial && input.amr.hybrid && finestLevel() && !average(1)) return rejected;
      if(!initial && input.amr.thermal_moment && !input.grid.transport)
        for(int l=0;l<=finestLevel();++l) material_guess(levels[l],width,l<finestLevel()?&leaf:nullptr);
      if(!predict) for(int l=0;l<=finestLevel();++l) fill(l,1,clock.time_s);
      const double impulse_dt=!initial && input.pressure_window().staged_waves()?h:0.;
      if(!pressure_state(initial,h,impulse_dt)) return rejected;
      initial=false;
      if(predict) {
        if(!correct_faces(dt,diffusion)) return rejected;
        --available;
        ++inner;
      } else {
        for(int l=0;l<=finestLevel();++l) if(!faces(l,1,false,clock)) return rejected;
        if(input.amr.nested) {
          diffusion=pressure_rates[3];
          available=1;
        }
      }
      if(finestLevel()) match_fluxes();
      if(s && !pressure_trial(s,dt,impulse_dt)) return rejected;
      return {Status{},!predict};
    };
    const auto result=s?pressure_sweeps(step,rejected,evaluate,[&]()->Status {
      if(!pressure_solve(h)) return rejected;
      if(input.amr.hybrid) pressure_guess(h);
      return {};
    }):evaluate().status;
    if(run.trace && !run.rank && input.amr.nested)
      std::printf("AMR pressure_coupling stage=%u full=%u inner=%u accepted=%d\n",s,
                  s?step.pressure_updates-sweeps-inner:1,inner,int(bool(result)));
    if(run.trace && !run.rank)
      std::printf("AMR pressure stage=%u levels=%d accepted=%d updates=%u cg=%u "
                  "linear=%.9g eos=%.9g velocity=%.9g state=%.9g continuity_kg_s=%.9g\n",
                  s,finestLevel()+1,int(bool(result)),step.pressure_updates-sweeps,
                  step.pressure_iterations-iterations,step.linear.relative,step.pressure_error,
                  step.predictor_error,step.conserved_error,step.continuity_kg_s);
    if(!result) return false;
    if(s && input.amr.hybrid && finestLevel() && !average(1)) return false;
    if(run.trace && input.amr.hybrid) {
      ax::ParallelDescriptor::ReduceLongSum(fan_counts,5);
      if(!run.rank) std::printf("AMR hybrid stage=%u direction_cfl=%.9g max_weight=%.9g "
          "projection=%lld blended=%lld hllc=%lld hlle=%lld two_donors=%lld\n",s,pressure_cfl,fan_weight,
          (long long)fan_counts[0],(long long)fan_counts[1],
          (long long)fan_counts[2],(long long)fan_counts[3],(long long)fan_counts[4]);
    }
    if(run.trace && input.amr.pdf.fields && input.pressure_window().staged_waves()) {
      ax::ParallelDescriptor::ReduceRealSum(opening_samples.data(),4);
      if(!run.rank) std::printf("AMR pdf_opening stage=%u out_kg_s=%.17g supply_kg_s=%.17g "
          "exterior_kg_s=%.17g sample_tv_kg_s=%.17g\n",s,opening_samples[0],opening_samples[1],
          opening_samples[2],opening_samples[3]);
    }
    if(run.trace && input.amr.thermal_moment && input.pressure_window().staged_waves()) {
      ax::ParallelDescriptor::ReduceRealSum(opening_energy.data(),2);
      if(!run.rank) std::printf("AMR thermal_opening stage=%u carried_abs_W=%.17g error_abs_W=%.17g\n",
                                s,opening_energy[0],opening_energy[1]);
    }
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
  if(run.trace && !run.rank && input.pressure_window().staged_waves())
    std::printf("AMR pressure_transport full_cfl=%.17g stage_cfl=%.17g transport_cfl=%.17g "
                "halvings=%u\n",step.peak_cfl,ark::gamma_ark*step.peak_cfl,pressure_cfl,step.halvings);
  return true;
}

} // namespace hundun::detail
