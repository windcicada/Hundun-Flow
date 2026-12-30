// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.12
#ifdef HUNDUN_COAST_RUNTIME
#include "flow_storage_detail.hpp"
#include "io_coast_detail.hpp"
#include "io_coast_spray_detail.hpp"
#include "chem_coast_detail.hpp"
#include "turb_vreman_detail.hpp"
#include <array>
#include <cmath>
#include <cstdio>

namespace hundun::detail {
namespace {
// The two pressure-storage tables have seven species in different orders.
// Keep components in the transport order, with units independent of that order.
constexpr int species=JlSpecies::count;
enum Column { mass, enthalpy, kinetic, pressure_volume, moles, width=moles+species };
enum Row { volume, inlet, immersed, discharge, return_flow, reaction, exchange, rows };
using Record=std::array<double,width>;

void add(Record& row, double amount, const float* state, int stride, int fields,
         const double* tail=nullptr) {
  row[mass]+=amount;
  for(int k=0;k<3;++k) {
    const double u=state[k*stride];
    row[kinetic]+=.5*amount*u*u;
  }
  const double weight=amount/fields;
  for(int i=0;i<fields;++i) {
    const auto* y=state+(PdfPlan::flow+(i+1)*(species+1))*stride;
    for(int k=0;k<species;++k) row[moles+k]+=weight*y[k*stride];
    row[enthalpy]+=weight*(y[species*stride]+(tail ? tail[i] : 0.));
  }
}

void print(const char* phase, const char* kind, const Record& row) {
  std::printf("CARRIER phase=%s kind=%s mass=%.17g h=%.17g kinetic=%.17g pV=%.17g "
              "amount=%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
              phase,kind,row[mass],row[enthalpy],row[kinetic],row[pressure_volume],
              row[moles],row[moles+1],row[moles+2],row[moles+3],row[moles+4],row[moles+5],row[moles+6]);
}
} // namespace

// Compare the actual incremental transport with the donor flux evaluated
// at the last pressure iterate. Read only the immutable pre-work fields.
// The three masses use the incoming flux, the projected flux and the EOS,
// respectively. This separation also exposes a finite continuity residual.
bool report_moment(CoastBlock& a,const float* incoming,const double* shift) {
  const auto g=flow_grid(a);
  const auto* rho=a.d("acoustic_mass");
  const auto* trial=a.d("storage_trial");
  const auto* tail=a.d("acoustic_h");
  const auto* pressure=a.d("pressure_trial");
  const auto* previous=a.f("pold");
  const auto* y=a.f("f")+a.pdf.flow*a.n;
  const auto* mean=a.f("fsc");
  const float* current[]{a.f("gi"),a.f("gj"),a.f("gk")};
  const double dt=a.dt;
  enum Term { material, pending, donor, lag, lag_l1, external, internal, blocked,
              continuity, pressure_rate, count };
  std::array<double,count> sum{};
  flow_each(a,[&](int p,const CorrectionGrid::Marks& mark,const auto& pos) {
    if(g.flag[p]!=1)return;
    const int q=pos[0]+1+(a.nx+2)*(pos[1]+1+(a.ny+2)*(pos[2]+1));
    double gain=a.liquid?-double(a.liquid->mass_kg_s[q]):0.;
    double h=0.;
    for(int i=0;i<a.pdf.fields;++i)
      h+=y[p+((i+1)*a.pdf.components+species)*a.n]+tail[p*a.pdf.fields+i];
    h/=a.pdf.fields;
    double delta=0.,transfer=0.;
    const double local=mean[p*a.pdf.components+species];
    for(int d=0;d<3;++d)for(int b=0;b<2;++b) {
      const int s=g.stride[d],face=p+b*s,other=p+(2*b-1)*s;
      const double start=incoming[d*a.n+face];
      gain+=(1-2*b)*start;
      const double dm=(2*b-1)*(start-current[d][face]);
      delta+=dm;
      const int label=mark[2*d+b];
      const bool inside=label==-100 && g.flag[other]==1;
      double add=0.;
      if(dm>0. && (inside || label==-1)) {
        const double src=inside?mean[other*a.pdf.components+species]:y[other+species*a.n];
        add=dm*(src-local);
      }
      transfer+=add;
      const auto target=inside?internal:(label==-1 || label==-2)?external:blocked;
      sum[target]+=dm*h+add;
    }
    const double old=g.volume[p]*rho[p]+dt*gain,projected=old+dt*delta;
    const double end=g.volume[p]*trial[p],next=h+shift[p];
    const double difference=projected*shift[p]/dt-transfer;
    sum[material]+=old*h;
    sum[pending]+=end*next;
    sum[donor]+=transfer;
    sum[lag]+=difference;
    sum[lag_l1]+=std::abs(difference);
    sum[continuity]+=(end-projected)*next/dt;
    sum[pressure_rate]+=g.volume[p]*(pressure[p]-previous[p])/dt;
  });
  if(MPI_Allreduce(MPI_IN_PLACE,sum.data(),count,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return false;
  for(double value:sum) if(!std::isfinite(value))return false;
  if(!a.rank)
    std::printf("PROJECTED_H material_J=%.17g pending_J=%.17g donor_W=%.17g lag_W=%.17g "
                "lag_L1_W=%.17g external_W=%.17g internal_W=%.17g blocked_W=%.17g "
                "continuity_W=%.17g pressure_W=%.17g\n",
                sum[material],sum[pending],sum[donor],sum[lag],sum[lag_l1],
                sum[external],sum[internal],sum[blocked],sum[continuity],sum[pressure_rate]);
  return true;
}

// Trace the accepted carrier at each end of a step. Surface rows are
// advective snapshots, not time-integrated scalar or diffusive fluxes.
bool report_inventory(CoastBlock& a,bool accepted) {
  const auto bc=predictor_boundary(a);
  const auto* state=a.f("f");
  const auto* feed=accepted ? a.f("fold") : state;
  const auto* gauge=a.f("p");
  const auto* cell=a.f("ajc");
  const auto* rho=a.d("acoustic_mass");
  const auto* h=a.d("acoustic_h");
  const auto* injector=a.i("inlet");
  const auto* power=accepted && a.liquid ? a.d("spray_kinetic") : nullptr;
  const auto* rate=accepted ? a.d("rdot") : nullptr;
  const float* flux[]{a.f("gi"),a.f("gj"),a.f("gk")};
  const int count=a.pdf.fields;
  std::array<Record,rows> sums{};
  a.each([&](int p,int i,int j,int k) {
    if(bc.fluid[p]!=1) return;
    const double v=std::abs(cell[p]),m=v*rho[p];
    add(sums[volume],m,state+p,a.n,count,h+count*p);
    sums[volume][pressure_volume]+=v*(a.back_pressure+gauge[p]);
    if(injector[p] && bc.fluid[p-a.sy]==0) {
      if(a.fuel_patch.empty()) add(sums[immersed],flux[1][p],feed+p,a.n,count);
      else add(sums[immersed],flux[1][p],a.fuel_patch.data(),1,count);
    }
    if(power) {
      // Parcel fields have one halo, carrier fields two. All three
      // exchange terms are already integrated over the recipient cell.
      const int q=i+1+(a.nx+2)*(j+1+(a.ny+2)*(k+1));
      sums[exchange][mass]-=a.liquid->mass_kg_s[q];
      sums[exchange][enthalpy]-=a.liquid->heat_w[q];
      sums[exchange][kinetic]+=power[p];
    }
    // Match the screen convention for an endpoint rate. The chemistry
    // source excludes subsequent composition closure and pressure work.
    if(rate) for(int k=0;k<species;++k)
      sums[reaction][moles+k]+=m*rate[p*a.pdf.components+k];
  });
  bc.faces([&](int side,int i,int p,int q,int mark) {
    if(bc.fluid[p]!=1) return;
    const double out=side%2 ? flux[side/2][q] : -flux[side/2][p];
    if(mark==-1 || mark==-10 || mark==-12)
      add(sums[inlet],-out,bc.data[side]+bc.fields*i,1,count);
    else if(mark==-2)
      add(sums[out>=0 ? discharge : return_flow],out,state+p,a.n,count,h+count*p);
  });
  static_assert(sizeof(sums)==rows*width*sizeof(double));
  if(MPI_Allreduce(MPI_IN_PLACE,sums.data(),rows*width,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return false;
  for(const auto& row:sums) for(double value:row) if(!std::isfinite(value)) return false;
  if(!a.rank) {
    if(!accepted) {
      const auto* mw=a.d("wm");
      for(int i=0;i<species;++i)
        std::printf("CARRIER_SPECIES slot=%d name=%s kg_kmol=%.17g\n",i,a.pdf.names[i].c_str(),mw[i]);
    }
    const char* phase=accepted ? "commit" : "transport";
    print(phase,"inventory",sums[volume]);
    print(phase,"inlet",sums[inlet]);
    print(phase,"immersed",sums[immersed]);
    print(phase,"outflow",sums[discharge]);
    print(phase,"backflow",sums[return_flow]);
    if(accepted) print(phase,"chemistry",sums[reaction]);
    if(power) print(phase,"exchange",sums[exchange]);
  }
  return true;
}
} // namespace hundun::detail
#endif
