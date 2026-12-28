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
