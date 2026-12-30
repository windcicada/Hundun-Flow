// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.12
#pragma once

#include "flow_step_detail.hpp"
#include "io_coast_detail.hpp"
#include "io_coast_spray_detail.hpp"

namespace hundun::detail {

// Mechanical fluxes at the same midpoint as the predictor. Only the
// work of the resolved and eddy stresses crosses an interior control
// surface. Fixed walls do no work. Open patches use zero viscous traction.
inline void mechanical_faces(CoastBlock& a,FlowWork& work,const CorrectionGrid& g){
  const int n=a.n;
  const auto *bar=a.f("fbar"),*mu=a.f("visc"),*eddy=a.f("gam_sgs");
  const CorrectionGrid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  std::vector<float> tensor(6*n);
  work.box.each(0,[&](const int*,int p,int){
    if(g.flag[p]!=1)return;
    const auto strain=VremanStress::sample(g,p,bar);
    int k=0;
    for(int i=0;i<3;++i)for(int j=i;j<3;++j)
      tensor[(k++)*n+p]=(mu[p]+eddy[p])*(strain.grad[i][j]+strain.grad[j][i]);
  });
  float* halo[6];
  for(int i=0;i<6;++i)halo[i]=tensor.data()+i*n;
  a.linear().exchange(halo,6,2,1);
  work.stress.assign(n,0.);
  work.kinetic.assign(3*n,0.f);
  flow_each(a,[&](int p,const CorrectionGrid::Marks& marks,const auto& pos){
    for(int d=0;d<3;++d)for(int b=pos[d]==0?0:1;b<2;++b){
      const int s=g.stride[d],l=b?p:p-s,r=l+s;
      const int mark=marks[d*2+b];
      if(mark!=-100 || g.flag[l]!=1 || g.flag[r]!=1)continue;
      const float w=g.weight[d][l];
      const auto area=g.face_area(d,l,vertex);
      double v[3],ke=0.,power=0.;
      for(int i=0;i<3;++i){
        v[i]=w*double(bar[l+i*n])+(1.-w)*bar[r+i*n];
        ke+=.5*v[i]*v[i];
      }
      int k=0;
      for(int i=0;i<3;++i)for(int j=i;j<3;++j){
        const auto* t=halo[k++];
        const double stress=w*double(t[l])+(1.-w)*t[r];
        power+=stress*(v[i]*area[j]+(i!=j?v[j]*area[i]:0.));
      }
      work.kinetic[d*n+r]=float(ke);
      work.stress[l]+=power;
      work.stress[r]-=power;
    }
  });
}

inline double projected_mass(const CoastBlock& a,const CorrectionGrid& g,
                             float* const* flux,const double* start,int p,int q){
  double gain=a.liquid ? -double(a.liquid->mass_kg_s[q]) : 0.;
  for(int d=0;d<3;++d)
    gain+=double(flux[d][p])-flux[d][p+g.stride[d]];
  return start[p]*g.volume[p]+double(a.dt)*gain;
}


// Work entering the converged pressure/energy row [J per physical step].
// Reset for each trial. Internal advection and stress sums should cancel
// across fluid faces, including rank interfaces. Inflow has positive sign.
struct MechanicalBudget {
  enum Index { inlet, fuel, discharge, interior, stress, liquid, lost, reset, motion, size };
  std::array<double,size> j{};

  bool report(CoastBlock& a) {
    if(MPI_Allreduce(MPI_IN_PLACE,j.data(),size,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
      return false;
    for(double x:j) if(!std::isfinite(x)) return false;
    if(!a.rank)
      std::printf("MECHANICAL_J inlet=%.17g immersed=%.17g outlet=%.17g internal=%.17g "
                  "stress=%.17g spray=%.17g loss=%.17g overwritten=%.17g motion=%.17g\n",
                  j[inlet],j[fuel],j[discharge],j[interior],j[stress],j[liquid],
                  j[lost],j[reset],j[motion]);
    return true;
  }
};

// Gas velocity already includes the pressure impulse and imposed inlet values.
// The outlet carries the final owner's kinetic energy with either sign.
inline bool gas_work(CoastBlock& a,FlowWork& work,const CorrectionGrid& g,
                     float* const* flux,const PredictorBoundary& bc,MechanicalBudget* trace) {
  const auto* start=a.d("acoustic_mass");
  const auto *old=a.f("fold"),*u=a.f("f");
  const int n=a.n;
  work.gas_work.resize(n);
  const auto* injector=a.i("inlet");
  auto kinetic=[](const float* f,int stride) {
    double val=0.;
    for(int k=0;k<3;++k)val+=.5*double(f[k*stride])*f[k*stride];
    return val;
  };
  bc.faces([&](int side,int i,int p,int q,int mark) {
    if(g.flag[p]!=1)return;
    const int face=side/2*n+(side%2?q:p);
    if(mark==-1)work.kinetic[face]=float(kinetic(bc.data[side]+bc.fields*i,1));
    else if(mark==-2)work.kinetic[face]=float(kinetic(u+p,n));
  });
  const double supplied=kinetic(a.fuel_patch.data(),1);
  bool valid=true;
  flow_each(a,[&](int p,const CorrectionGrid::Marks& marks,const auto&){
    if(g.flag[p]!=1)return;
    const double V=g.volume[p],m=projected_mass(a,g,flux,start,p,work.compact(p));
    if(!(m>0.)){valid=false;return;}
    double rate=work.stress[p];
    if(injector[p] && !g.flag[p-a.sy]){
      rate+=supplied*flux[1][p];
      if(trace) trace->j[MechanicalBudget::fuel]+=double(a.dt)*supplied*flux[1][p];
    }
    for(int d=0;d<3;++d)for(int b=0;b<2;++b){
      const int s=g.stride[d],q=p+(2*b-1)*s;
      const int label=marks[2*d+b];
      if(label!=-1 && label!=-2 && (label!=-100 || g.flag[q]!=1))continue;
      const double adv=(1-2*b)*double(flux[d][p+b*s])*work.kinetic[d*n+p+b*s];
      rate+=adv;
      if(trace) trace->j[label==-1?MechanicalBudget::inlet:
                         label==-2?MechanicalBudget::discharge:MechanicalBudget::interior]+=a.dt*adv;
    }
    const double dK=V*start[p]*kinetic(old+p,n)-m*kinetic(u+p,n);
    work.gas_work[p]={m,(dK+double(a.dt)*rate)/V,0.};
    if(trace){
      trace->j[MechanicalBudget::stress]+=double(a.dt)*work.stress[p];
      trace->j[MechanicalBudget::lost]+=dK;
      trace->j[MechanicalBudget::motion]+=V*work.gas_work[p].motion;
    }
  });
  for(const auto& [p,change]:a.inlet_kinetic){
    work.gas_work[p].inlet=change;
    if(trace) trace->j[MechanicalBudget::reset]+=g.volume[p]*start[p]*change;
  }
  return a.minimum(valid?1.f:0.f)>0.f;
}

// At fixed conservative flux obtain the end mass from continuity.
// Evaluate pressure work from the total energy equation using the same
// carrier mass, velocity and midpoint face convention as momentum.
// "commit" writes velocity only after the coupled residual has passed.
inline bool transport_velocity(CoastBlock& a,FlowWork& work,const CorrectionGrid& g,
                               float* const* flux,bool commit,bool trace,
                               MechanicalBudget* audit=nullptr){
  const int n=a.n;
  const auto *old=a.f("fold"), *bar=a.f("fbar"), *mid=a.f("rhobar");
  const auto *start=a.d("acoustic_mass"), *end=a.d("storage_trial");
  const auto* pressure=a.d("pressure_trial");
  const auto* p0=a.f("pold");
  const auto *power=commit?nullptr:a.d("spray_kinetic");
  auto* adv=a.d("adv_pressure");
  auto* velocity=a.f("f");
  double changes[6]{};
  bool valid=true;
  flow_each(a,[&](int p,const CorrectionGrid::Marks& marks,const auto&){
    if(g.flag[p]!=1)return;
    const double V=g.volume[p],dt=a.dt;
    double mass=end[p]*V;
    if(!commit){
      mass=projected_mass(a,g,flux,start,p,work.compact(p));
      if(!(mass>0.)){valid=false;return;}
    }
    // The scalar row interpolates the imposed inlet. Momentum carries
    // the prescribed velocity. The outlet uses the new owner midpoint.
    double diagonal=mass, out=0., transport=0.;
    double impulse[3]{};
    for(int k=0;k<3;++k){
      const int j=p+k*n;
      impulse[k]=(mid[p]*V-mass)*(double(velocity[j])-old[j])+
                 (mass-start[p]*V)*(double(bar[j])-old[j]);
    }
    for(int d=0;d<3;++d)for(int b=0;b<2;++b){
      const int s=g.stride[d],l=b?p:p-s,q=b?p+s:p-s;
      const int mark=marks[2*d+b];
      if(mark!=-1&&mark!=-2&&(mark!=-100||g.flag[q]!=1))continue;
      const int face=d*n+l+s;
      const double span=(2*b-1)*dt;
      const double incoming=span*work.incoming[face];
      const double projected=span*flux[d][l+s];
      if(mark==-2){
        diagonal+=.5*projected;
        out+=projected;
      }
      if(!commit && mark==-100){
        transport+=projected*work.kinetic[face];
        if(audit) audit->j[MechanicalBudget::interior]-=projected*work.kinetic[face];
      }
      const double w=b?1.-g.weight[d][l]:g.weight[d][l];
      for(int k=0;k<3;++k){
        const int j=p+n*k;
        if(mark==-2){
          impulse[k]-=projected*(.5*(double(old[j])+velocity[j])-bar[j]);
        }else{
          const double u=bar[q+n*k];
          impulse[k]+=(incoming*w-projected*(mark==-1?1.:w))*(u-bar[j]);
          if(!commit && mark==-1){
            transport+=.5*projected*u*u;
            if(audit) audit->j[MechanicalBudget::inlet]-=.5*projected*u*u;
          }
        }
      }
    }
    if(!(diagonal>0.)){valid=false;return;}
    double kinetic=0.;
    for(int k=0;k<3;++k){
      const int j=p+n*k;
      float& v=velocity[j];
      const float updated=float(v+impulse[k]/diagonal);
      if(!std::isfinite(updated)){valid=false;return;}
      if(!commit){
        const double u=old[j], next=updated, mean=.5*(u+next);
        kinetic+=.5*(V*start[p]*u*u-mass*next*next);
        transport+=.5*out*mean*mean;
        if(audit) audit->j[MechanicalBudget::discharge]-=.5*out*mean*mean;
      }else{
        if(trace){
          changes[k]+=(double(updated)-v)*mass/dt;
          changes[3+k]=std::max(changes[3+k],std::abs(double(updated)-v));
        }
        v=updated;
      }
    }
    if(!commit){
      const double energy=kinetic-transport+dt*(work.stress[p]+power[p]);
      if(audit){
        audit->j[MechanicalBudget::lost]+=kinetic;
        audit->j[MechanicalBudget::liquid]+=dt*power[p];
        audit->j[MechanicalBudget::stress]+=dt*work.stress[p];
        audit->j[MechanicalBudget::motion]+=energy;
      }
      const double dp=pressure[p]-p0[p], factor=work.mixture[p]*V/mass;
      work.response[p]=factor;
      adv[p]=factor*(dp+energy/V)-dp;
    }
  });
  if(!a.minimum(valid?1.f:0.f))return false;
  if(trace){
    MPI_Allreduce(MPI_IN_PLACE,changes,3,MPI_DOUBLE,MPI_SUM,a.comm);
    MPI_Allreduce(MPI_IN_PLACE,changes+3,3,MPI_DOUBLE,MPI_MAX,a.comm);
    if(!a.rank)std::printf("MOMENTUM transfer_N=%.12g,%.12g,%.12g peak_m_s=%.9g,%.9g,%.9g\n",
        changes[0],changes[1],changes[2],changes[3],changes[4],changes[5]);
  }
  return true;
}

} // namespace hundun::detail
