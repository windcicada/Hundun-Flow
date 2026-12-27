// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.12
#ifdef HUNDUN_COAST_RUNTIME
#include "flow_storage_detail.hpp"
#include "flow_acoustic_detail.hpp"
#include "flow_impedance_detail.hpp"
#include "flow_step_detail.hpp"
#include "io_coast_detail.hpp"
#include "flow_energy_detail.hpp"
#include <cstdio>

namespace hundun::detail {
namespace {
// Pressure work updates the h slots after the PDF moments were formed.
// Propagate the post-work moments used by the next auxiliary-field seed.
void outlet_moments(CoastBlock& a,const PredictorBoundary& bc) {
  auto* mean=a.f("fsc");
  auto* var=a.has("fsc2")?a.f("fsc2"):nullptr;
  const auto* flag=a.i("imbflag");
  bc.faces([&](int,int,int p,int q,int mark){
    if(mark!=-2 || flag[p]!=1)return;
    mean[8*q+7]=mean[8*p+7];
    if(var)var[8*q+7]=var[8*p+7];
  });
}

#ifdef HUNDUN_COAST_IJ
// Set the mean characteristic once. The imported instantaneous velocity
// is still used by transport and momentum, never as a permanent DC level.
bool start_mean(CoastBlock& a,const PredictorBoundary& bc,const CorrectionGrid& g) {
  double area_rho=0.;
  if(!impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    const double rho=g.density[f.owner];
    area_rho+=f.size*rho;
    return rho>0. && std::isfinite(rho);
  }))return false;
  if(MPI_Allreduce(MPI_IN_PLACE,&area_rho,1,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)return false;
  if(!a.minimum(area_rho>0. && a.feed_rate>0. && std::isfinite(area_rho) ? 1.f : 0.f))return false;
  *a.arrays["outlet_speed"].allocate<double>(1)=a.feed_rate/area_rho;
  return true;
}
#endif
} // namespace

bool start_storage(CoastBlock& a,bool resume) {
#ifndef HUNDUN_COAST_IJ
  if(!a.rank) std::fprintf(stderr,"Acoustic mode requires the IJ backend\n");
  return false;
#else
  if(a.pdf.fields!=4 || a.pdf.species!=7 || !(a.back_pressure>0.))return false;
  const int n=a.n;
  auto* p=a.f("p");
  auto* abs_p=a.arrays["absolute_p"].allocate<float>(n);
  auto* rho=a.f("rho");
  const auto* flag=a.i("imbflag");
  a.arrays["sound"].allocate<float>(n);
  for(const auto* key:{"storage_trial","pressure_trial","storage_slope","adv_pressure"})
    a.arrays[key].allocate<double>(n);
  const bool absolute=a.archive_absolute;
  const auto bc=predictor_boundary(a);
  // Translate the original fixed-pressure outlet only in the opt-in model.
  // Relative pressure uses a zero-gradient ghost; the mass boundary is Robin.
  bc.faces([&](int side,int i,int,int,int mark){
    if(CorrectionGrid::outlet(mark))
      a.i(std::array{"ibs","ibn","ibw","ibe","ibl","ibr"}[side])[i]=-2;
  });
  if(!resume){
    if(a.mean_outlet) {
      if(!start_mean(a,bc,flow_grid(a)))return false;
    } else if(!a.radiation_outlet) {
      a.arrays["acoustic_out"].allocate<float>(n);
      if(!init_impedance(a,bc,flow_grid(a)))return false;
    }
    a.arrays["acoustic_mass"].allocate<double>(n);
    a.arrays["acoustic_h"].allocate<double>(4*n);
    auto save=[&](const char* key) {
      if(std::find(a.saved.begin(),a.saved.end(),key)==a.saved.end())a.saved.emplace_back(key);
    };
    if(!a.radiation_outlet)save(a.mean_outlet?"outlet_speed":"acoustic_out");
    save("acoustic_mass");
    save("acoustic_h");
    if(absolute){
      bool valid=true;
      a.each([&](int j,int,int,int){
        if(flag[j]==1 && !(p[j]>0.f && std::isfinite(p[j])))valid=false;
      });
      if(!a.minimum(valid ? 1.f : 0.f))return false;
    }
    auto* old=a.d("acoustic_mass");
    for(int j=0;j<n;++j){
      old[j]=rho[j];
      p[j]=absolute && p[j]>0.f ? float(double(p[j])-a.back_pressure) : 0.f;
    }
    // On a compressible import the old ghost belonged to a prescribed
    // pressure patch. Establish the new patch before computing grad(p_old).
    if(absolute){
      bc.faces([&](int,int,int owner,int ghost,int mark){if(mark!=-100)p[ghost]=p[owner];});
      a.exchange(p,2,true);
    }
  }
  for(int j=0;j<n;++j)abs_p[j]=float(a.back_pressure+p[j]);
  if(a.mean_outlet) {
    double speed=*a.d("outlet_speed"),range[]{speed,-speed};
    if(!a.minimum(std::isfinite(speed)?1.f:0.f))return false;
    if(MPI_Allreduce(MPI_IN_PLACE,range,2,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)return false;
    if(range[0]!=-range[1])return false;
    if(!a.rank)std::printf("OUTLET state=%s feed_kg_s=%.12g reference_m_s=%.12g\n",
        resume?"native":"import",a.feed_rate,speed);
  }
  // Earlier radiation checkpoints stored the spray ghost moments before
  // pressure work. Rebuild these derived values, never the saved flux.
  if(resume && a.radiation_outlet && a.liquid)outlet_moments(a,bc);
  if(a.radiation_outlet && !a.rank)
    std::printf("OUTLET state=%s reference=interior_supply backflow=local_product "
                "restart_kind=%s\n",resume?"native":"import",a.manifest_kind());
  a.use_ij=true;
  a.pressure_reference=-1;
  if(!a.rank)std::printf("ACOUSTIC initial=%s p0_Pa=%.12g solver=IJ boundary=%s inventory=harmonic work=%s experimental=1\n",
      resume?"native":absolute?"absolute_archive":"uniform_thermodynamic",a.back_pressure,a.isentropic_outlet?"isentropic":a.radiation_outlet?"radiation":"impedance",a.liquid?"total_energy":"material");
  return true;
#endif
}

namespace {
// Only roundoff-sized negative species are suppressed for the EOS.
void eos_species(std::array<double,8>& y) {
  double sum=0.;
  for(int k=0;k<7;++k)sum+=std::abs(y[k]);
  for(int k=0;k<7;++k)
    if(y[k]<0. && -y[k]<=8.*std::numeric_limits<float>::epsilon()*sum)y[k]=0.;
}
} // namespace

// Freeze the characteristic before transport, chemistry and pressure work.
// In particular, a spray energy solve's pressure derivative is not c^-2.
bool sample_outlet_sound(CoastBlock& a) {
  const auto bc=predictor_boundary(a);
  const auto g=flow_grid(a);
  const auto* field=a.f("f")+a.pdf.flow*a.n;
  const auto* extra=a.d("acoustic_h");
  const auto* mass=a.d("acoustic_mass");
  const auto* p=a.f("p");
  a.outlet_sound.clear();
  return impedance_faces(a,bc,g,[&](const ImpedanceFace& f){
    const int j=f.owner;
    std::array<std::array<double,8>,4> y;
    for(int i=0;i<4;++i){
      for(int k=0;k<8;++k)y[i][k]=field[j+(8*(i+1)+k)*a.n];
      eos_species(y[i]);
      y[i][7]+=extra[4*j+i];
    }
    AcousticState<4> state{};
    if(!(mass[j]>0.) || !acoustic_state(a.acoustic_gas,y,a.back_pressure,p[j],p[j],0.,state))
      return false;
    // Carry the local isentropic exponent onto the actual stored inventory.
    const double c=state.sound*std::sqrt(state.density/mass[j]);
    if(!(c>0. && std::isfinite(c)))return false;
    a.outlet_sound.emplace_back(j,c);
    return true;
  });
}

// Compare the mass sign used for transport with the signed post-work
// state. These are advective snapshots, not a second energy source.
bool report_exit(CoastBlock& a,const char* phase) {
  const auto bc=predictor_boundary(a);
  const auto g=flow_grid(a);
  const auto* field=a.f("f");
  const auto* temperature=a.f("temp");
  const auto* mw=a.d("wm");
  const int fuel=a.liquid?a.pdf.inverse.at(6):int(JlSpecies::ch4);
  const int oxygen=a.liquid?a.pdf.inverse.at(4):int(JlSpecies::o2);
  const auto* blend=a.has("inlet_blend")?a.f("inlet_blend"):nullptr;
  const float* flux[]={a.f("gi"),a.f("gj"),a.f("gk")};
  const auto* mean=a.f("fsc");
  const auto* var=a.has("fsc2")?a.f("fsc2"):nullptr;
  double q[13]{};
  if(!impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    const double mass=f.sign*flux[f.axis][f.right];
    ++q[0];q[1]+=mass;
    const auto j=8*f.owner+7,k=8*f.ghost+7;
    if(mean[j]!=mean[k])++q[11];
    if(var && var[j]!=var[k])++q[12];
    if(mass>=0.)return true;
    ++q[2];q[3]-=mass;q[4]+=f.size;q[5]-=mass*temperature[f.owner];
    double normal=0.;
    for(int k=0;k<3;++k)normal+=f.sign*double(field[f.owner+k*a.n])*f.area[k];
    if(normal>=0.){++q[6];q[10]-=mass;}
    for(int i=1;i<=a.pdf.fields;++i){
      const auto* x=field+(a.pdf.flow+i*a.pdf.components)*a.n+f.owner;
      const double m=-mass/a.pdf.fields;
      q[7]+=m*x[a.pdf.species*a.n];
      q[8]+=m*x[oxygen*a.n]*mw[oxygen];
      if(!blend || blend[JlSpecies::ch4]>0.f)q[9]+=m*x[fuel*a.n]*mw[fuel];
      if(blend && blend[JlSpecies::h2]>0.f)q[9]+=m*x[JlSpecies::h2*a.n]*mw[JlSpecies::h2];
    }
    return true;
  }))return false;
  if(MPI_Allreduce(MPI_IN_PLACE,q,13,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)return false;
  if(!a.rank)std::printf("EXIT_STATE phase=%s faces=%.0f net_kg_s=%.13g reversed=%.0f "
       "inward_kg_s=%.13g inward_m2=%.12g inward_K_kg_s=%.12g outward_owner=%.0f "
       "inward_h_W=%.12g inward_o2_kg_s=%.12g inward_fuel_kg_s=%.12g "
       "outward_owner_inward_kg_s=%.12g h_mean_gap_faces=%.0f h_var_gap_faces=%.0f\n",
       phase,q[0],q[1],q[2],q[3],q[4],q[5],q[6],q[7],q[8],q[9],q[10],q[11],q[12]);
  return true;
}

// Save the explicit transport of pressure before the first momentum sweep.
// All corrections start from the same post-chemistry scalar fields.
bool prepare_storage(CoastBlock& a,FlowWork& work) {
  if(a.liquid){
    work.mixture.resize(a.n);
    work.response.assign(a.n,1.);
  }
  auto* adv=a.d("adv_pressure");
  auto* trial=a.d("pressure_trial");
  const auto* old=a.f("pold");
  const auto* velocity=a.f("fold");
  const float* g[]={a.f("dpdx"),a.f("dpdy"),a.f("dpdz")};
  const auto* flag=a.i("imbflag");
  for(int j=0;j<a.n;++j)trial[j]=old[j];
  a.each([&](int j,int,int,int){
    if(flag[j]!=1)return;
    double value=0.;
    for(int d=0;d<3;++d)value+=double(velocity[j+d*a.n])*g[d][j];
    adv[j]=a.dt*value;
  });
  return refresh_storage(a,work,false);
}

bool refresh_storage(CoastBlock& a,FlowWork& work,bool commit) {
  const int n=a.n;
  const auto* flag=a.i("imbflag");
  const auto *old=a.f("pold");
  const auto *pressure=a.d("pressure_trial"),*adv=a.d("adv_pressure");
  auto *mass=a.d("acoustic_mass"),*trial=a.d("storage_trial"),*slope=a.d("storage_slope");
  auto *extra=a.d("acoustic_h");
  auto *rho=a.f("rho"),*temp=a.f("temp"),*sound=a.f("sound"),*absolute=a.f("absolute_p");
  auto *drhodt=a.f("drhodt"),*drhodp=a.f("drhodp"),*mean=a.f("fsc");
  auto *var=a.has("fsc2")?a.f("fsc2"):nullptr;
  auto *field=a.f("f")+a.pdf.flow*n;
  const bool pending=!commit && !work.enthalpy_shift.empty();
  const auto* trial_y=pending?a.f("fbar")+a.pdf.flow*n:field;
  auto *ft=a.f("field_temperature"),*fr=a.f("field_density");
  const auto* volume=a.f("ajc");
  // Alongside the inventory, reduce capacitance C [kg/Pa], outlet
  // mass per length M [kg/m], admittance Y [kg/(s Pa)] and wave F [kg/s].
  double stats[10]{},peak[4]{};
  int bad=0;
  a.each([&](int j,int,int,int){
    if(flag[j]!=1)return;
    std::array<std::array<double,8>,4> y;
    for(int i=0;i<4;++i){
      const int off=j+8*(i+1)*n;
      for(int k=0;k<7;++k)y[i][k]=trial_y[off+k*n];
      y[i][7]=field[off+7*n];
      eos_species(y[i]);
      y[i][7]+=extra[4*j+i];
      if(pending)y[i][7]+=work.enthalpy_shift[j];
    }
    AcousticState<4> state{};
    if(!acoustic_state(a.acoustic_gas,y,a.back_pressure,old[j],pressure[j],adv[j],state,
                       a.liquid?work.response[j]:1.)){
      if(!bad)for(int i=0;i<4;++i) {
        auto& x=y[i];
        double t=300.,cp=0.,err=0.,r0=0.,t0=0.;
        acoustic::Mixture mix(a.acoustic_gas,x);
        bool ok=mix.prepare(),before=ok && mix.invert(x[7],t,cp,err);
        double h=x[7]+(pressure[j]-old[j]+adv[j])*mix.gas*t/(a.back_pressure+old[j]);
        bool after=before && mix.invert(h,t,cp,err);
        bool legacy=a.acoustic_gas.invert(x,a.back_pressure+old[j],r0,t0);
        if(!after)std::fprintf(stderr,"ACOUSTIC_EOS rank=%d i=%d valid=%d before=%d legacy=%d min=%.8g Tref=%.10g T=%.10g err=%.9g cp=%.9g h=%.10g h1=%.10g\n",a.rank,i,ok,before,legacy,*std::min_element(x.begin(),x.begin()+7),t0,t,err,cp,x[7],h);
      }
      if(!bad++)std::fprintf(stderr,"ACOUSTIC invalid rank=%d p=%d old=%g trial=%g adv=%g h=%g\n",
          a.rank,j,double(old[j]),pressure[j],adv[j],y[0][7]);
      return;
    }
    if(a.liquid)work.mixture[j]=state.old_density;
    rho[j]=float(state.density);
    temp[j]=float(state.temperature);
    trial[j]=state.density;
    slope[j]=state.drhodp;
    sound[j]=float(state.sound);
    drhodp[j]=float(state.drhodp);
    drhodt[j]=float((trial[j]-mass[j])/a.dt);
    if(!commit)return;
    const double w=volume[j]*mass[j];
    if(a.mean_outlet)stats[6]+=volume[j]*state.drhodp;
    stats[0]+=volume[j]*mass[j]; stats[1]+=volume[j]*trial[j];
    stats[2]+=state.work*w; stats[3]+=state.energy_error*w;
    stats[4]+=std::abs(state.energy_error)*w;
    stats[5]+=volume[j]*(trial[j]-mass[j])/a.dt;
    peak[0]=std::max(peak[0],std::abs(state.mass_error));
    peak[1]=std::max(peak[1],std::abs(state.energy_error));
    peak[2]=std::max(peak[2],std::abs(pressure[j]));
    peak[3]=std::max(peak[3],std::abs(pressure[j]-old[j]));
    // The projection is over. Retain the double rate in scratch for the
    // independent spray mass balance, before replacing the old inventory.
    const double change=(trial[j]-mass[j])/a.dt;
    mass[j]=trial[j];
    trial[j]=change;
    double h=0.,square=0.;
    for(int i=0;i<4;++i){
      auto& value=field[j+(8*(i+1)+7)*n];
      value=float(state.h[i]);
      extra[4*j+i]=state.h[i]-value;
      ft[5*j+i+1]=float(state.t[i]);fr[5*j+i+1]=float(state.rho[i]);
      h+=.25*value;square+=.25*double(value)*value;
    }
    mean[8*j+7]=float(h);
    if(var)var[8*j+7]=float(std::max(0.,square-h*h));
    field[j+7*n]=float(field[j+7*n]+state.work);
    std::array<float,8> aux;
    for(int k=0;k<8;++k)aux[k]=field[j+k*n];
    if(!a.acoustic_gas.invert(aux,a.back_pressure+pressure[j],fr[5*j],ft[5*j]))++bad;
  });
  if(a.maximum(float(bad))!=0.f)return false;
  const auto bc=predictor_boundary(a);
  bc.faces([&](int,int,int p,int q,int mark){
    if(mark!=-2 || !flag[p])return;
    rho[q]=rho[p];temp[q]=temp[p];drhodp[q]=drhodp[p];
  });
  a.exchange(rho,2,true);
  if(commit){
    a.exchange(temp,2,true);
    // Recreate the reaction input from the identical persisted gauge,
    // including wall and MPI ghosts, on both continuation paths.
    const auto* gauge=a.f("p");
    for(int j=0;j<n;++j)absolute[j]=float(a.back_pressure+gauge[j]);
    for(int i=0;i<5;++i){
      auto* enthalpy=field+(8*i+7)*n;
      bc.faces([&](int,int,int p,int q,int mark){if(mark==-2)enthalpy[q]=enthalpy[p];});
      a.exchange(enthalpy,2,true);
    }
    if(a.mean_outlet || a.radiation_outlet)outlet_moments(a,bc);
    float* moments[]={mean+7,var ? var+7 : nullptr};
    a.linear().exchange(moments,var?2:1,2,2,a.aligned_gas(),8);
    if(a.mean_outlet) {
      const auto g=flow_grid(a);
      const auto* mid=a.f("rhobar");
      if(!impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
        const double gain=float(f.size/sound[f.owner]);
        stats[7]+=f.size*g.interpolate(f.axis,f.left,mid);
        stats[8]+=gain;
        stats[9]+=gain*gauge[f.owner];
        return true;
      }))return false;
    }
    if(MPI_Allreduce(MPI_IN_PLACE,stats,a.mean_outlet?10:6,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)return false;
    if(a.mean_outlet) {
      const OutletMean mean_out{stats[6],stats[7],stats[8],stats[9]};
      double& speed=*a.d("outlet_speed");
      double next{};
      if(!mean_out.advance(a.dt,speed,next))return false;
      if(!a.rank)std::printf("MEAN_OUTLET speed=%.14g next=%.14g base_kg_s=%.14g wave_kg_s=%.14g "
          "C=%.14g M=%.14g Y=%.14g rate_s_inv=%.14g\n",speed,next,mean_out.area_rho*speed,
          mean_out.wave,mean_out.capacity,mean_out.area_rho,mean_out.admittance,mean_out.rate());
      speed=next;
    }
    MPI_Allreduce(MPI_IN_PLACE,peak,4,MPI_DOUBLE,MPI_MAX,a.comm);
    if(!a.rank)std::printf("STORAGE mass_old=%.14g mass=%.14g work_J=%.12g energy_J=%.12g abs_J=%.12g rate=%.12g eos_peak=%.9g h_peak=%.9g gauge_peak=%.12g increment=%.12g\n",
        stats[0],stats[1],stats[2],stats[3],stats[4],stats[5],peak[0],peak[1],peak[2],peak[3]);
  }
  return true;
}

namespace {
// The first projection sees the assembled inlet and the already reduced
// current vapor source. Freeze both coefficients through all outer sweeps.
bool prepare_radiation(CoastBlock& a,RadiationBoundary& law,const PredictorBoundary& bc,
                       const CorrectionGrid& g,float* const* flux,bool trace) {
  if(law.ready)return true;
  const auto* old=a.f("fold");
  const auto* gauge=a.f("pold");
  const auto* mass=a.d("acoustic_mass");
  const auto* sound=a.f("sound");
  std::vector<RadiationFace> data;
  std::vector<OutletTangent> waves;
  if(a.isentropic_outlet)waves.reserve(a.outlet_sound.size());
  double sum[5]{}; // air, mass per length, positive and negative base, masked ghosts
  if(a.liquid)bc.faces([&](int side,int,int p,int q,int mark) {
    if(mark==-1 && g.flag[p]==1)sum[0]+=(side%2?-1.:1.)*flux[side/2][side%2?q:p];
  });
  if(!impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
    const int j=f.owner;
    double normal=0.;
    for(int k=0;k<3;++k)normal+=double(old[j+k*a.n])*f.area[k];
    normal*=f.sign/f.size;
    RadiationFace face;
    if(a.isentropic_outlet){
      const auto index=waves.size();
      if(index>=a.outlet_sound.size() || a.outlet_sound[index].first!=j)return false;
      auto& tangent=waves.emplace_back();
      if(!tangent.prepare(f.size,mass[j],a.outlet_sound[index].second,normal,gauge[j],a.back_pressure))
        return false;
      face=tangent.reference;
    }else{
      if(!(mass[j]>0. && sound[j]>std::abs(normal)))return false;
      face=RadiationFace::from_owner(f.size,mass[j],sound[j],normal,gauge[j]);
    }
    data.push_back(face);
    law.faces.push_back({j,f.ghost,0.,0.f});
    sum[1]+=face.weight;
    sum[face.velocity>0.?2:3]+=face.mass(0.);
    if(!g.flag[f.ghost])++sum[4];
    return face.weight>0. && std::isfinite(face.mass(0.));
  }))return false;
  if(MPI_Allreduce(MPI_IN_PLACE,sum,5,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)return false;
  // Gas feed already includes immersed fuel. Never reduce either replicated rate again.
  const double inlet=a.liquid?sum[0]:a.feed_rate;
  if(!(inlet>0. && sum[1]>0. && std::isfinite(sum[1])))return false;
  const double target=inlet+a.vapor_rate;
  if(!(target>=0. && std::isfinite(target)))return false;
  const auto supply=RadiationSupply::match(target,sum[1],sum[2],sum[3]);
  bool valid=true;
  for(std::size_t i=0;i<data.size();++i) {
    auto& entry=law.faces[i];
    const double shift=supply.offset(data[i].velocity);
    entry.base=data[i].mass(shift);
    if(a.isentropic_outlet){
      const auto& wave=waves[i];
      entry.anchor=wave.mass(shift);
      entry.gauge=wave.pressure;
      entry.slope=float(wave.gain(shift));
      valid&=wave.valid(shift);
    }else{
      entry.anchor=entry.base;
      entry.slope=float(data[i].gain(shift));
      valid&=data[i].valid(shift);
    }
    valid&=entry.slope>0.f && std::isfinite(entry.slope);
  }
  if(a.minimum(valid?1.f:0.f)==0.f)return false;
  if(trace && !a.rank)std::printf("RADIATION inlet_kg_s=%.14g vapor_kg_s=%.14g "
      "raw_kg_s=%.14g shift_m_s=%.14g forward_scale=%.14g raw_reverse_kg_s=%.14g masked=%.0f\n",
      inlet,a.vapor_rate,sum[2]+sum[3],supply.addition,supply.scale,sum[3],sum[4]);
  law.ready=true;
  return true;
}
} // namespace

// One pressure increment updates all internal faces and the same velocity
// impulse. Density advection is lagged to the next momentum sweep.
// Re-evaluate the nonlinear EOS residual at fixed transported scalars.
bool project_storage(CoastBlock& a,FlowWork& work,const PredictorBoundary& bc,
                     FlowSweep& sweep,const CorrectionGrid& g,float* const* flux,
                     bool trace,CoastCpu* cpu) {
  auto *f=a.f("f"), *dp=f+3*a.n, *p=a.f("p");
  const int n=a.n;
  auto* pressure=a.d("pressure_trial");
  const auto *mass=a.d("acoustic_mass"),*trial=a.d("storage_trial"),*slope=a.d("storage_slope");
  auto* mid=a.f("rhobar");
  const CorrectionGrid::Views velocity{f,f+n,f+2*n};
  // Keep the predictor only for an explicit spray trace. Differences
  // cover the whole nonlinear solve, not just the last inner correction.
  std::vector<float> extra(n),predicted;
  if(trace && a.liquid){
    predicted.resize(7*n);
    std::copy_n(f,3*n,predicted.data());
    std::copy_n(p,n,predicted.data()+3*n);
    for(int d=0;d<3;++d)std::copy_n(flux[d],n,predicted.data()+(4+d)*n);
  }
  auto& result=sweep.equation[4];
  unsigned iterations=0;
  if(work.conductance.empty())return false;
  if(a.radiation_outlet && !prepare_radiation(a,work.radiation,bc,g,flux,trace))return false;
  if(work.total_energy)mechanical_faces(a,work,g);
  IjHierarchy* shared=nullptr;
#ifdef HUNDUN_COAST_IJ
  IjHierarchy hierarchy;
  if(a.reuse_amg)shared=&hierarchy;
#endif
  for(int it=0;;++it) {
    double balance[3]{},largest=0.;
    if(a.device) {
      auto& dev=*a.device;
      dev.admittance.clear();
      if(!assemble_impedance(a,work,bc,g,flux,&dev.admittance) ||
         !dev.project(a.dt,mass,trial,slope,flux))return false;
      int i=0;
      bool valid=true;
      work.box.each(0,[&](const int*,int j,int q) {
        const auto& cell=dev.cells[i++];
        if(g.flag[j]!=1)return;
        valid&=std::isfinite(cell.rhs) && std::isfinite(cell.fixed);
        work.rows[q].rhs=cell.rhs;
        work.conductance[q].fixed=cell.fixed;
        balance[0]+=cell.error;
        balance[1]+=std::abs(cell.error);
        balance[2]+=cell.rate;
        largest=std::max(largest,std::abs(cell.error));
      });
      if(!valid)return false;
      for(const auto& face:dev.admittance) {
        auto& fixed=work.conductance[face.first].fixed;
        fixed+=face.second;
        if(!std::isfinite(fixed))return false;
      }
    } else {
      auto residual=[&](int j,int q){
        double out=0.;
        for(int d=0;d<3;++d)
          out+=double(flux[d][j+g.stride[d]])-flux[d][j];
        const double source=a.liquid ? -double(a.liquid->mass_kg_s[q]) : 0.;
        return source-out-double(g.volume[j])*(trial[j]-mass[j])/a.dt;
      };
      // Use the actual integrated mass equation. In particular a closed
      // single cell still has a positive storage coefficient.
      work.box.each(0,[&](const int*,int j,int q){
        if(g.flag[j]!=1)return;
        auto& row=work.rows[q];
        row.rhs=float(residual(j,q)/g.volume[j]);
        work.conductance[q].fixed=float(double(g.volume[j])*slope[j]/a.dt);
      });
      if(!assemble_impedance(a,work,bc,g,flux))return false;
      work.box.each(0,[&](const int*,int j,int q){
        if(g.flag[j]!=1)return;
        const double error=residual(j,q);
        work.rows[q].rhs=float(error/g.volume[j]);
        balance[0]+=error;
        balance[1]+=std::abs(error);
        balance[2]+=double(g.volume[j])*(trial[j]-mass[j])/a.dt;
        largest=std::max(largest,std::abs(error));
      });
    }
    MPI_Allreduce(MPI_IN_PLACE,balance,3,MPI_DOUBLE,MPI_SUM,a.comm);
    MPI_Allreduce(MPI_IN_PLACE,&largest,1,MPI_DOUBLE,MPI_MAX,a.comm);
    if(!a.rank)std::printf("ACOUSTIC_BALANCE iter=%d residual_kg_s=%.12g L1=%.12g peak=%.12g storage=%.12g\n",
                           it,balance[0],balance[1],largest,balance[2]);
    if(it && std::abs(balance[0])<1.e-8 && balance[1]<2.e-5)break;
    if(it==6)return false;
    const auto tick=cpu ? CoastCpu::now() : 0.;
    result=work.solve(a,3,shared,it);
    if(cpu)cpu->pressure.record(tick);
    if(!result.valid)return false;
    iterations+=result.iterations;
    work.pressure_field(a,bc,g,dp);
    work.pressure_field(a,bc,g,extra.data(),work.remainder.data());
    if(!update_impedance(a,bc,g,flux,dp,extra.data(),work.radiation))return false;
    flow_each(a,[&](int j,const CorrectionGrid::Marks& marks,const auto& pos){
      if(g.flag[j]==1){
        const auto update=g.correct(j,dp,marks,velocity,0.f,extra.data(),mid);
        for(int d=0;d<3;++d)f[j+d*n]=update.velocity[d];
        pressure[j]+=double(dp[j])+extra[j];
        p[j]=float(pressure[j]);
      }
      for(int d=0;d<3;++d){
        const int s=g.stride[d];
        auto face=[&](int b,int mark) {
          if(mark!=-100 || g.flag[b]!=1 || g.flag[b-s]!=1)return;
          float& x=flux[d][b];
          x=g.corrected_flux(d,b,mark,x,dp,extra.data());
        };
        if(!pos[d])face(j,marks[2*d]);
        face(j+s,marks[2*d+1]);
      }
    });
    if(work.total_energy){
      // One predictor and one corrector, both from the incoming PDF.
      // Keep the corrected composition fixed in the pressure/energy
      // Newton solve. Commit the realizations only on convergence.
      if(it<2){
        const auto& saved=work.material.empty()?work.incoming:work.material;
        const float* start[]={saved.data(),saved.data()+n,saved.data()+2*n};
        auto* rho=a.d("storage_trial");
        work.box.each(0,[&](const int*,int j,int q){
          if(g.flag[j]==1)rho[j]=projected_mass(a,g,flux,mass,j,q)/g.volume[j];
        });
        work.enthalpy_shift.resize(n);
        if(!transport_moment(a,start,work.enthalpy_shift.data()))return false;
        if(!refresh_storage(a,work,false))return false;
      }
      if(!transport_velocity(a,work,g,flux,false,false))return false;
    }
    if(!refresh_storage(a,work,false))return false;
  }
  result.iterations=iterations;
  if(work.total_energy && !commit_moment(a,work.enthalpy_shift.data()))return false;
  if(a.liquid && !transport_velocity(a,work,g,flux,true,trace))return false;
  for(int c=0;c<3;++c)
    if(!bc.apply(c,f+c*n,{f,f+n,f+2*n},[&](float* v){a.exchange(v,2,true);},true))return false;
  if(!commit_impedance(a,bc,g,flux,trace))return false;
  if(trace && a.radiation_outlet){
    double totals[5]{},normal_mach=0.;
    const auto* sound=a.f("sound");
    std::size_t index=0;
    if(!impedance_faces(a,bc,g,[&](const ImpedanceFace& f) {
      if(index>=work.radiation.faces.size())return false;
      const auto& law=work.radiation.faces[index++];
      const double wave=a.isentropic_outlet?law.flux(p[f.owner])-law.base:law.slope*double(p[f.owner]);
      totals[4]+=law.flux(0.)-law.base;
      totals[0]+=law.base;
      totals[1]+=wave;
      totals[2]+=std::abs(f.sign*double(flux[f.axis][f.right])-law.base-wave);
      totals[3]+=law.slope;
      const double speed=std::abs(double(flux[f.axis][f.right]))/(f.size*g.interpolate(f.axis,f.left,mid));
      if(!std::isfinite(speed))return false;
      const double c=a.isentropic_outlet?a.outlet_sound[index-1].second:sound[f.owner];
      normal_mach=std::max(normal_mach,speed/c);
      return true;
    }))return false;
    if(MPI_Allreduce(MPI_IN_PLACE,totals,5,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)return false;
    if(MPI_Allreduce(MPI_IN_PLACE,&normal_mach,1,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)return false;
    if(!a.rank && a.isentropic_outlet)
      std::printf("EXIT_TANGENT curvature_kg_s=%.14g pressure_kg_s=%.14g\n",totals[4],totals[1]-totals[4]);
    if(!a.rank)std::printf("EXIT_LAW base_kg_s=%.14g wave_kg_s=%.14g L1_kg_s=%.12g gain_kg_s_Pa=%.14g face_Ma=%.9g\n",
         totals[0],totals[1],totals[2],totals[3],normal_mach);
  }
  if(!predicted.empty()){
    using Grid=CorrectionGrid;
    const int extent[]={a.nx,a.ny,a.nz};
    const float* past=a.f("fold");
    const auto* initial=predicted.data();
    const Grid::Views before{initial,initial+n,initial+2*n};
    const Grid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
    double impulse[3]{};
    flow_each(a,[&](int j,const Grid::Marks& marks,const auto& pos){
      if(g.flag[j]!=1)return;
      sweep.budget.cell(g.volume[j],pressure[j]-initial[3*n+j],j,
                        {past,past+n,past+2*n},before,{f[j],f[n+j],f[2*n+j]});
      for(int d=0;d<3;++d){
        const int b=j+g.stride[d];
        const auto* start=initial+(4+d)*n;
        if(!pos[d])sweep.budget.face(start[j],flux[d][j],marks[2*d],true,true);
        const bool edge=pos[d]+1==extent[d];
        if(edge || g.flag[b]==1)
          sweep.budget.face(start[b],flux[d][b],marks[2*d+1],false,edge);
        if(marks[2*d+1]!=-100 || g.flag[b]!=1)continue;
        const double delta=double(flux[d][b])-start[b];
        const double rebuilt=double(g.predict(d,j,vertex,velocity,velocity,mid).mass)
                            -g.predict(d,j,vertex,before,before,mid).mass;
        impulse[0]+=delta*delta;
        impulse[1]+=rebuilt*rebuilt;
        impulse[2]+=(delta-rebuilt)*(delta-rebuilt);
      }
    });
    MPI_Allreduce(MPI_IN_PLACE,impulse,3,MPI_DOUBLE,MPI_SUM,a.comm);
    if(!a.rank)std::printf("IMPULSE_FACE compact_L2=%.12g interpolated_L2=%.12g difference_L2=%.12g\n",
                            std::sqrt(impulse[0]),std::sqrt(impulse[1]),std::sqrt(impulse[2]));
  }
  if(trace){
    double section[6]{},peak=0.,mach=0.;
    for(int side=0;side<2;++side){
      if(!impedance_faces(a,bc,g,[&](const ImpedanceFace& face){
        section[3*side]+=face.size;
        section[3*side+1]+=face.size*pressure[face.owner];
        section[3*side+2]+=face.sign*flux[face.axis][face.right];
        return true;
      },-1-side))return false;
    }
    const auto* sound=a.f("sound");
    work.box.each(0,[&](const int*,int j,int){
      if(g.flag[j]!=1)return;
      const double speed=std::hypot(f[j],f[j+n],f[j+2*n]);
      peak=std::max(peak,speed);
      mach=std::max(mach,speed/sound[j]);
    });
    MPI_Allreduce(MPI_IN_PLACE,section,6,MPI_DOUBLE,MPI_SUM,a.comm);
    MPI_Allreduce(MPI_IN_PLACE,&peak,1,MPI_DOUBLE,MPI_MAX,a.comm);
    MPI_Allreduce(MPI_IN_PLACE,&mach,1,MPI_DOUBLE,MPI_MAX,a.comm);
    if(!a.rank && section[0]>0. && section[3]>0.){
      const double in=section[1]/section[0],out=section[4]/section[3];
      std::printf("SECTION pin_Pa=%.12g pout_Pa=%.12g drop_Pa=%.12g in_kg_s=%.12g out_kg_s=%.12g speed_m_s=%.12g mach_peak=%.12g\n",
                  in,out,in-out,-section[2],section[5],peak,mach);
    }
  }
  bc.faces([&](int,int,int owner,int ghost,int mark){if(mark!=-100)p[ghost]=p[owner];});
  a.exchange(p,2,true);
  return true;
}

} // namespace hundun::detail
#endif
