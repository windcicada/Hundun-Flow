// SPDX-License-Identifier: Apache-2.0
// One real grid_vv partition per rank. Use the prepared gas only for its
// thermodynamic plan and background mixture. All openings are sealed here.
#include "discrete_gradient_detail.hpp"
#include "io_mesh_blocks_detail.hpp"
#include "supersonic_case_detail.hpp"
#include "supersonic_metric_detail.hpp"

#include <cstdio>
#include <stdexcept>

namespace {
using namespace hundun;
using namespace hundun::detail;
namespace m=hundun::detail::metric;
const auto group=MPI_COMM_WORLD;

void demand(bool ok,const char* text) {
  if (!ok) throw std::runtime_error(text);
}
template<std::size_t N>
void reduce(double (&v)[N],MPI_Op op) {
  MPI_Allreduce(MPI_IN_PLACE,v,N,MPI_DOUBLE,op,group);
}
double length(Real3 v) { return std::sqrt(m::dot(v,v)); }

void pressure(const m::Mesh& mesh) {
  const auto& b=mesh.grid;
  const std::size_t n=b.node.size();
  const Real3 exact{.65,-.48,.91};
  std::vector<double> scalar(n),area(n),base(n),adjusted(n);
  std::vector<Real3> grad(n);
  m::Workspace work;
  auto bc=[&](const m::Panel& v) {
    if (b.site[v.q]==m::Site::exterior) return m::Sample{false,m::dot(v.face.centre,exact)};
    return m::Sample{true,m::dot(v.face.area,exact)/length(v.face.area)};
  };
  b.each([&](int p,int,int,int) { if (b.wet[p]) scalar[p]=m::dot(b.centre[p],exact); });
  demand(m::gradients(group,b,mesh.join,work,scalar.data(),grad.data(),bc),"gradient stencil");
  double peak[6]{},sum[4]{};
  auto flux=[&](const m::Panel& v,double* r) {
    auto g=m::split(b,v,scalar.data(),grad.data(),bc);
    const auto s=v.face.area;
    r[0]=b.wet[v.q]?g.main:g.integral();
    r[1]=g.integral();
    r[2]=length(s);
    const double target=m::dot(s,exact);
    peak[0]=std::max(peak[0],std::abs(r[0]-target)/r[2]);
    peak[1]=std::max(peak[1],std::abs(r[1]-target)/r[2]);
    sum[0]+=1;
    if (!b.wet[v.q]) sum[1]+=r[1];
    if (b.site[v.q]==m::Site::partition && b.wet[v.q]) sum[2]+=1;
    return std::isfinite(r[1]);
  };
  auto add=[&](int p,int,double sign,const double* r) {
    base[p]+=sign*r[0]; adjusted[p]+=sign*r[1]; area[p]+=r[2];
  };
  demand(m::sweep(group,b,mesh.join,3,work,flux,add),"gradient flux");
  b.each([&](int p,int,int,int) {
    if (!b.wet[p]) return;
    peak[2]=std::max(peak[2],length(m::difference(grad[p],exact)));
    peak[3]=std::max(peak[3],std::abs(base[p])/area[p]);
    peak[4]=std::max(peak[4],std::abs(adjusted[p])/area[p]);
    if (!(area[p]>0.)) peak[5]=1;
    sum[3]+=adjusted[p];
  });
  reduce(peak,MPI_MAX); reduce(sum,MPI_SUM);
  if (!mesh.join.rank)
    std::printf("LINEAR faces=%.0f mpi=%.0f grad=%.9g two=%.9g corrected=%.9g "
                "div_base=%.9g div=%.9g boundary=%.9g net=%.9g\n",
                sum[0],sum[2],peak[2],peak[0],peak[1],peak[3],peak[4],sum[1],sum[3]);
  demand(peak[2]<1.e-9 && peak[1]<1.e-9 && peak[4]<1.e-9 && !peak[5],"linear consistency");
}

void gas_check(const m::Mesh& mesh,GasCase& c) {
  const auto& b=mesh.grid;
  const auto& gas=c.gas;
  const std::size_t n=b.node.size(),ns=gas.thermo().independent_species_count();
  const int w=int(ns)+5;
  std::vector<double> y(ns),rho_y(ns),after(ns);
  GasRecovery state;
  state.primitive.fractions={y.data(),ns};
  demand(!c.regions.empty() && bool(gas.recover(c.regions.front().state,state)),"background");
  state.primitive.velocity={};
  GasConserved initial{};
  initial.species_density={rho_y.data(),ns};
  demand(bool(gas.conserve(state.primitive,initial)),"energy");
  const auto reference=gas_face(initial,state);
  demand(reference.sound_speed>0. && reference.pressure_pa>0.,"initial state");
  std::vector<GasFace> cell(n);
  std::vector<m::Signal> wave(n);
  std::vector<double> residual(n*w);
  m::GasWork work;
  for (int flow=0;flow<2;++flow) {
    b.each([&](int p,int,int,int) {
      if (!b.wet[p]) return;
      cell[p]=reference;
      if (flow) {
        auto& v=cell[p];
        const auto x=b.centre[p];
        const double r=1.+.01*std::sin(57*x.x+31*x.y);
        v.velocity={4.*std::cos(12*x.z),2.*std::sin(34*x.x),3.*std::sin(56*x.y)};
        v.pressure_pa*=r; v.density*=r;
        v.energy_density=r*reference.energy_density+.5*v.density*m::dot(v.velocity,v.velocity);
      }
    });
    std::fill(wave.begin(),wave.end(),m::Signal{});
    std::fill(residual.begin(),residual.end(),0.);
    double wall[5]{},maxima[5]{},counts[3]{};
    auto boundary=[&](const m::Panel& v,Real3 normal,const GasFace& q,GasFlux& f,std::uint64_t& tails) {
      if (!wall_flux(&gas.thermo(),q,normal,f,tails)) return false;
      const double a=length(v.face.area);
      wall[0]+=1;
      wall[1]+=a*f.momentum.x; wall[2]+=a*f.momentum.y; wall[3]+=a*f.momentum.z;
      wall[4]+=a*length(f.momentum);
      if (f.mass!=0. || f.energy!=0.) return false;
      for (std::size_t j=0;j<ns;++j) if (f.species.data[j]!=0.) return false;
      return true;
    };
    auto add=[&](int p,int side,double sign,const double* r) {
      for (int k=0;k<w;++k) residual[std::size_t(p)*w+k]+=sign*r[k];
      wave[p].add(side,r[w]);
      counts[0]+=1;
    };
    demand(m::inviscid(group,b,mesh.join,gas,GasWave::all_speed,cell.data(),work,boundary,add),
           "inviscid flux");
    b.each([&](int p,int,int,int) {
      if (b.wet[p]) maxima[0]=std::max(maxima[0],wave[p].rate(b.volume[p]));
    });
    reduce(maxima,MPI_MAX);
    const double dt=.1/maxima[0];
    std::vector<double> balance(2*w);
    state.primitive.fractions={after.data(),ns};
    b.each([&](int p,int,int,int) {
      if (!b.wet[p]) return;
      counts[1]+=1;
      const auto* r=&residual[std::size_t(p)*w];
      for (int k=0;k<w;++k) { balance[k]+=r[k]; balance[w+k]+=std::abs(r[k]); }
      const auto& v=cell[p];
      const double scale=dt/b.volume[p];
      GasConserved trial;
      trial.density=v.density-scale*r[0];
      trial.momentum_density={v.density*v.velocity.x-scale*r[1],
                              v.density*v.velocity.y-scale*r[2],
                              v.density*v.velocity.z-scale*r[3]};
      trial.energy_density=v.energy_density-scale*r[4];
      trial.species_density={rho_y.data(),ns};
      for (std::size_t j=0;j<ns;++j) rho_y[j]=v.density*y[j]-scale*r[j+5];
      if (!gas.recover(trial,state,v.temperature_k)) { ++counts[2]; return; }
      const auto& u=state.primitive;
      maxima[1]=std::max(maxima[1],length(m::difference(u.velocity,v.velocity)));
      maxima[2]=std::max(maxima[2],std::abs(u.pressure_pa-v.pressure_pa)/v.pressure_pa);
      maxima[3]=std::max(maxima[3],std::abs(u.temperature_k-v.temperature_k));
      for (std::size_t j=0;j<ns;++j)
        maxima[4]=std::max(maxima[4],std::abs(y[j]-after[j]));
    });
    reduce(wall,MPI_SUM); reduce(counts,MPI_SUM); reduce(maxima,MPI_MAX);
    MPI_Allreduce(MPI_IN_PLACE,balance.data(),int(balance.size()),MPI_DOUBLE,MPI_SUM,group);
    double defect=0.;
    for (int k=0;k<w;++k) {
      const bool force=k>0 && k<4;
      const double residual_sum=balance[k]-(force ? wall[k] : 0.);
      const double scale=balance[w+k]+(force ? wall[4] : 0.);
      if (scale>0.) defect=std::max(defect,std::abs(residual_sum)/scale);
    }
    if (!mesh.join.rank)
      std::printf("GAS flow=%d species=%zu wall=%.0f updates=%.0f dt=%.10g "
                  "delta_u=%.8g rel_p=%.8g delta_T=%.8g delta_Y=%.8g "
                  "invalid=%.0f boundary_N=%.9g,%.9g,%.9g mass=%.8g energy=%.8g budget=%.8g\n",
                  flow,ns+1,wall[0],counts[0],dt,maxima[1],maxima[2],maxima[3],maxima[4],
                  counts[2],wall[1],wall[2],wall[3],balance[0],balance[4],defect);
    demand(counts[0]==6*counts[1] && !counts[2] && defect<1.e-10,"closed physical inventory");
    if (!flow) demand(maxima[1]<1.e-9 && maxima[2]<1.e-10 && maxima[3]<1.e-7,"uniform rest");
    else demand(maxima[1]>0. && maxima[4]<1.e-10,"advection");
  }
}
}  // namespace

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rc=0;
  try {
    demand(argc==4,"usage: mesh_operators Decomp surface-mm.stl prepared-density");
    auto mesh=m::read_blocks(group,argv[1],argv[2]);
    GasCase c;
    demand(bool(read_gas_case(argv[3],c)),"gas input");
    pressure(mesh);
    gas_check(mesh,c);
  } catch (const std::exception& e) {
    int rank=0;
    MPI_Comm_rank(group,&rank);
    if (!rank) std::fprintf(stderr,"operators: %s\n",e.what());
    rc=1;
  }
  MPI_Finalize();
  return rc;
}
