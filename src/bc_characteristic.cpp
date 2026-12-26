// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "app_archive_detail.hpp"
#include "pdf_shared_detail.hpp"

namespace hundun::detail {

// The characteristic relation is applied once per completed step. All
// momentum corrections see the pressure supplied by the previous step.
// The normal velocity difference uses the endpoints, not a swept value.
bool shared_outlet(CoastBlock& a) {
  auto& model=*a.shared;
  const auto grid=flow_grid(a);
  const auto bc=predictor_boundary(a);
  const CorrectionGrid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  const auto* old=a.f("fold"),*velocity=a.f("f"),*temp=a.f("temp");
  const auto* mean=a.f("fsc");
  const auto* weight=a.d("wm");
  const auto* rho=a.f("rho");
  auto* pressure=a.f("p");
  std::vector<double> y(a.pdf.species);
  const auto sound=[&](int q,double t) {
    const float* amounts=mean+a.pdf.components*q;
    double sum=0.;
    for (int k=0;k<a.pdf.species;++k) sum+=y[k]=weight[k]*std::max(0.f,amounts[k]);
    if (!(sum>0.)) return 0.;
    for (auto& value:y) value/=sum;
    GasPoint state;
    if (!model.phase.pt(pressure[q],t,y.data(),state)) return 0.;
    const double rt=pressure[q]/state.rho;
    const double cv=state.cp-rt/t;
    return cv>0. ? std::sqrt(rt*state.cp/cv) : 0.;
  };
  struct Exit {int ghost; double c,du;};
  std::vector<Exit> faces;
  bool ok=true;
  double area=0.,weighted=0.;
  float peak=0.f;
  bc.faces([&](int side,int,int p,int q,int mark) {
    if (mark!=-60) return;
    auto normal=grid.face_area(side/2,side%2 ? p : q,vertex);
    const float length=MomentumState::length(normal);
    const double c=sound(q,temp[q]),speed=sound(q,temp[p]);
    if (!(length>0.f && c>0. && speed>0. && rho[q]>0.f)) {ok=false;return;}
    double du=0.,square=0.;
    for (int d=0;d<3;++d) {
      const int r=q+a.n*d;
      du+=normal[d]*double(velocity[r]-old[r]);
      square+=double(old[r])*old[r];
    }
    const double mach=std::sqrt(square)/c;
    area+=length;
    weighted+=length*mach;
    peak=std::max(peak,float(mach));
    faces.push_back({q,speed,(side%2 ? du : -du)/length});
  });
  if (!a.minimum(ok ? 1.f : 0.f)) return false;
  double mach=0.;
  if (model.bluff()) {
    double values[]={weighted,area};
    if (MPI_Allreduce(MPI_IN_PLACE,values,2,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS ||
        !(values[1]>0.)) return false;
    mach=values[0]/values[1];
  } else mach=a.maximum(peak);
  mach=std::max(.01,mach);
  for (auto [q,c,du]:faces) {
    const double relax=a.dt*model.sigma*c*std::max(0.,1.-mach*mach)/model.length;
    pressure[q]=float((pressure[q]+rho[q]*c*du+relax*model.pressure)/(1.+relax));
    if (!(pressure[q]>0 && std::isfinite(pressure[q]))) ok=false;
  }
  if (!a.rank) std::printf("OUTLET target_Pa=%.9g Mach_%s=%.9g length_m=%.9g sigma=%.9g\n",
                           model.pressure,model.bluff() ? "area" : "peak",
                           mach,model.length,model.sigma);
  return a.minimum(ok ? 1.f : 0.f)>0.f;
}
}  // namespace hundun::detail
