// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "io_coast_detail.hpp"
#include "pdf_moment_detail.hpp"
#include "pdf_kerosene_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "flow_storage_detail.hpp"
#include "flow_grid_detail.hpp"
#include "turb_vreman_detail.hpp"

#include <optional>

namespace hundun::detail {

// Transport advances the auxiliary equation without stochastic forcing.
// Project the four physical samples once, before the nonlinear reaction.
// An admissible mean fixes the species totals and leaves h differences intact.
bool align_moment(CoastBlock& a,const ReactingFields& fields,
                  const MomentCell::Moles& weight,float& defect) {
  constexpr int inert=JlSpecies::n2;
  constexpr double roundoff=32.*std::numeric_limits<float>::epsilon();
  const auto* volume=a.f("ajc");
  const auto* rho=a.f("rho");
  double counts[5]{},peak[3]{};
  a.each([&](int p,int,int,int){
    if(fields.flag[p]!=1)return;
    MomentCell::Scalar target;
    MomentCell::Ensemble cloud;
    fields.load(p,target,cloud);
    const double mass=double(volume[p])*rho[p];
    int largest=0;
    double total=0.;
    // A feasibility tolerance applies only to float storage of the mean.
    // Do not rescale a materially invalid transported composition.
    for(int j=0;j<7;++j) {
      if(!std::isfinite(target[j]) || (j!=inert && target[j]*weight[j]<-roundoff)) {
        ++counts[0];return;
      }
      if(j==inert)continue;
      if(target[j]<0.f){
        ++counts[1];counts[2]-=mass*target[j]*weight[j];
        target[j]=0.f;
      }
      if(target[j]*weight[j]>target[largest]*weight[largest])largest=j;
      total+=target[j]*weight[j];
    }
    if(total>1.) {
      ++counts[3];counts[4]+=mass*(total-1.);
      peak[0]=std::max(peak[0],total-1.);
      if(total>1.+roundoff){++counts[0];return;}
      const double other=total-target[largest]*weight[largest];
      target[largest]=std::nextafter(float((1.-other)/weight[largest]),0.f);
      total=other+target[largest]*weight[largest];
    }
    if(!std::isfinite(target[7]) || total>1.){++counts[0];return;}
    target[inert]=float((1.-total)/weight[inert]);
    for(const auto& field:cloud){
      double sum=0.;
      for(int j=0;j<8;++j){
        if(!std::isfinite(field[j])){++counts[0];return;}
        if(j<7)sum+=weight[j]*std::max(field[j],0.f);
      }
      defect=std::max(defect,std::abs(1.f-float(sum)));
    }
    if(!match_moment(target,cloud,weight,inert)){++counts[0];return;}
    for(int j=0;j<8;++j){
      double mean=0.;
      for(int i=0;i<4;++i){
        const float v=cloud[i][j];
        if(!std::isfinite(v) || (j<7 && v<0.f)){++counts[0];return;}
        fields.scalar[8*(i+1)+j][p]=v;
        mean+=.25*v;
      }
      fields.scalar[j][p]=target[j];
      auto& gap=peak[j==7?2:1];
      gap=std::max(gap,std::abs(mean-target[j])*(j==7?1.:weight[j]));
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,counts,5,MPI_DOUBLE,MPI_SUM,a.comm);
  MPI_Allreduce(MPI_IN_PLACE,peak,3,MPI_DOUBLE,MPI_MAX,a.comm);
  if(!a.rank)std::printf("ALIGN failed=%.0f negative=%.0f missing_kg=%.12g over=%.0f excess_kg=%.12g excess_peak=%.9g mass_fraction_peak=%.9g h_peak_J_kg=%.9g\n",
                         counts[0],counts[1],counts[2],counts[3],counts[4],peak[0],peak[1],peak[2]);
  return counts[0]==0.;
}

// The scalar equations used the incoming mass flux. Transport only the
// difference to the last sweep's flux, after the individual reactors
// have finished. In specific variables the outflow cancels against the
// inventory change. Across an internal face both owners use one donor.
bool transport_moment(CoastBlock& a,const float* const* incoming,double* shift,bool refine) {
  const auto g=flow_grid(a);
  const int n=a.n;
  const float* current[]={a.f("gi"),a.f("gj"),a.f("gk")};
  const auto* storage=a.d("storage_trial");
  auto* mean=a.f("fsc");
  const auto* first=a.f("f")+a.pdf.flow*n;
  // Momentum uses only the leading slots of fbar. Keep all donors and
  // physical fields immutable until the pressure solve has converged.
  auto* staged=a.f("fbar")+a.pdf.flow*n;
  const int inert=a.liquid ? KeroseneOrder(a.pdf).n2 : int(JlSpecies::n2);
  MomentCell::Moles weight;
  std::copy_n(a.d("wm"),7,weight.begin());
  bool valid=true;
  double peak=0.,change=0.,rounded=0.,rate=0.,maximum=0.;
  flow_each(a,[&](int p,const CorrectionGrid::Marks& mark,const auto&){
    if(g.flag[p]!=1)return;
    const double m=storage[p]*g.volume[p];
    if(!(m>0.)){valid=false;return;}
    double delta[8]{},sum=0.;
    for(int d=0;d<3;++d){
      const int s=g.stride[d];
      for(int b=0;b<2;++b){
        const int face=p+b*s, q=p+(2*b-1)*s, label=mark[2*d+b];
        if(label!=-1 && (label!=-100 || g.flag[q]!=1))continue;
        const double dm=(2*b-1)*(double(incoming[d][face])-current[d][face]);
        if(dm<=0.)continue;
        const double fraction=a.dt*dm/m;
        sum+=fraction;
        for(int j=0;j<8;++j){
          const double donor=label==-1 ? first[j*n+q] : mean[8*q+j];
          delta[j]+=fraction*(donor-mean[8*p+j]);
        }
      }
    }
    peak=std::max(peak,sum);
    if(!(sum<=1.)){valid=false;return;}
    shift[p]=delta[7];
    if(sum==0.){
      for(int k=0;k<40;++k)staged[p+k*n]=first[p+k*n];
      return;
    }
    MomentCell::Ensemble fields{};
    MomentCell::Scalar target{};
    for(int j=0;j<8;++j){
      const double t=mean[p*8+j]+delta[j];
      target[j]=float(j==7?t:std::max(0.,t));
      if(refine && j<7 && j!=inert && t>0.){
        const float previous=staged[p+j*n];
        const float next=moment_target(t,previous);
        if(next!=target[j]){
          const double dy=std::abs(t-next)*weight[j];
          maximum=std::max(maximum,dy);
          rate+=dy*m/a.dt;
          ++rounded;
          target[j]=next;
        }
      }
      for(int i=0;i<4;++i)fields[i][j]=first[p+(8*(i+1)+j)*n];
    }
    if(!match_moment(target,fields,weight,inert,false)){valid=false;return;}
    for(int j=0;j<8;++j)staged[p+j*n]=target[j];
    for(int i=0;i<4;++i)for(int j=0;j<7;++j)
      staged[p+(8*(i+1)+j)*n]=fields[i][j];
    change+=m*std::abs(delta[7]);
  });
  const double cfl=a.maximum(float(peak));
  if(!a.minimum(valid?1.f:0.f)){
    if(!a.rank)std::fprintf(stderr,"Invalid scalar flux correction, peak CFL %.9g\n",cfl);
    return false;
  }
  if(refine){
    const auto count=a.sum(float(rounded));
    const auto l1=a.sum(float(rate));
    const auto high=a.maximum(float(maximum));
    if(!a.rank)std::printf("MOMENT_ROUND targets=%.0f sum_kg_s=%.12g max_fraction=%.12g\n",
                           double(count),double(l1),double(high));
  }
  change=a.sum(float(change));
  if(!a.rank)std::printf("MOMENT correction=donor cfl=%.9g h_L1_J=%.12g\n",cfl,change);

  return true;
}

bool commit_moment(CoastBlock& a,const double* shift){
  const auto g=flow_grid(a);
  const int n=a.n;
  auto* mean=a.f("fsc");
  auto* var=a.has("fsc2")?a.f("fsc2"):nullptr;
  auto* total=a.has("sumn")?a.f("sumn"):nullptr;
  auto* f=a.f("f");
  auto* first=f+a.pdf.flow*n;
  const auto* staged=a.f("fbar")+a.pdf.flow*n;
  auto* extra=a.d("acoustic_h");
  const auto id=a.liquid ? std::make_optional<KeroseneOrder>(a.pdf) : std::nullopt;
  const ReactingStreams streams{*a.f("f_c1"),*a.f("f_h1"),*a.f("f_o2")};
  a.each([&](int p,int,int,int){
    if(g.flag[p]!=1)return;
    // With a constrained gas mean the committed realizations define the
    // next auxiliary state. A zero face correction can otherwise leave a
    // signed trace from subtracting near-equal chemistry increments.
    if(a.conservative_pdf){
      for(int j=0;j<7;++j){
        float sum=0.f;
        for(int i=0;i<4;++i)sum+=staged[p+(8*(i+1)+j)*n];
        first[p+j*n]=.25f*sum;
      }
      first[p+7*n]=staged[p+7*n];
    } else {
      for(int j=0;j<8;++j)first[p+j*n]=staged[p+j*n];
    }
    for(int i=0;i<4;++i){
      const int off=p+8*(i+1)*n;
      for(int j=0;j<7;++j)first[off+j*n]=staged[off+j*n];
      double& tail=extra[4*p+i];
      auto& value=first[off+7*n];
      const double h=double(value)+tail+shift[p];
      value=float(h);
      tail=h-value;
    }
  });

  // Commit the halo only once, regardless of the number of pressure trials.
  auto bc=predictor_boundary(a);
  auto& comm=a.linear();
  for(int i=0;i<5;++i){
    float* block[8];
    for(int j=0;j<8;++j)block[j]=first+(8*i+j)*n;
    bc.faces([&](int,int,int p,int q,int label){
      if(label==-2||label==-5)for(auto* x:block)x[q]=x[p];
    });
    comm.exchange(block,8,2,2,a.aligned_gas());
    for(auto* x:block)bc.edges(x);
  }
  bc.box.each(1,[&](const int*,int p,int){
    if(g.flag[p]!=1)return;
    MomentCell::Ensemble fields{};
    for(int i=0;i<4;++i)for(int j=0;j<8;++j)fields[i][j]=first[p+(8*(i+1)+j)*n];
    const auto values=MomentCell::Recovery::moment(fields);
    float s=0.f;
    for(int j=0;j<8;++j){
      mean[p*8+j]=values[j];
      if(j<7)s+=values[j];
      float square=0.f;
      for(const auto& row:fields)square+=row[j]*row[j];
      if(var)var[p*8+j]=std::max(0.f,.25f*square-values[j]*values[j]);
    }
    if(total)total[p]=s;
    // The gas flow solver has already advanced an independent mixture fraction.
    if(id)f[4*n+p]=id->fraction(mean+8*p,streams);
  });
  float* send[16];
  for(int j=0;j<8;++j){send[j]=mean+j;if(var)send[j+8]=var+j;}
  comm.exchange(send,var?16:8,2,2,a.aligned_gas(),8);
  return true;
}

}  // namespace hundun::detail
#endif
