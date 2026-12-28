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

namespace {
#if defined(HUNDUN_COAST_IJ) || defined(HUNDUN_CUDA_RUNNER)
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

bool start_storage(CoastBlock& a,bool resume,bool resident) {
#if !defined(HUNDUN_COAST_IJ) && !defined(HUNDUN_CUDA_RUNNER)
  if(!a.rank) std::fprintf(stderr,"Acoustic mode requires the IJ backend\n");
  return false;
#else
#ifdef HUNDUN_CUDA_RUNNER
  if(!resident) return false;
#endif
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
  if(!a.rank)std::printf("ACOUSTIC initial=%s p0_Pa=%.12g solver=%s boundary=%s inventory=harmonic work=%s experimental=1\n",
      resume?"native":absolute?"absolute_archive":"uniform_thermodynamic",a.back_pressure,
      resident?"cuda_gmres_diag":"IJ",
      a.isentropic_outlet?"isentropic":a.radiation_outlet?"radiation":a.mean_outlet?"mean_pressure":"impedance",(a.liquid || a.conservative_pdf)?"total_energy":"material");
  return true;
#endif
}

} // namespace hundun::detail
#endif
