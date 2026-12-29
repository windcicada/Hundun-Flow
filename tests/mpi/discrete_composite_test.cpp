// SPDX-License-Identifier: Apache-2.0
#include "discrete_composite_detail.hpp"
#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun::detail::composite;
using V=std::array<double,9>;
using Quad=std::array<Piece,4>;
constexpr double bulk=140000.;
int rank{};
void check(bool ok,const char* name) {
  if(!ok) {
    std::fprintf(stderr,"rank %d failed: %s\n",rank,name);
    MPI_Abort(MPI_COMM_WORLD,1);
  }
}
double dot(const V& a,const V& b) {
  double v=0.;
  for(int i=0;i<9;++i) v+=a[i]*b[i];
  return v;
}
double fine_rho(int j) {
  constexpr double r[]{.5,1.25,2.,4.};
  return r[j%4];
}
Quad interface() {
  Quad f{};
  for(int j=0;j<4;++j)
    f[j]={.25,.5,.25*fine_rho(j),j&1?.25:-.25,j&2?.25:-.25};
  return f;
}
void affine(const Patch& patch,const Quad& face) {
  std::array<double,4> jump{};
  for(int j=0;j<4;++j)
    jump[j]=-3.*face[j].y-5.*face[j].z;
  const auto tangential=fit(patch,face.data(),4,jump.data());
  double raw=0.,fixed=0.;
  for(int j=0;j<4;++j) {
    const auto v=face[j];
    const auto g=respond(v,tangential,jump[j]);
    raw=std::max(raw,std::abs(v.coefficient()*jump[j]));
    fixed=std::max(fixed,std::abs(g.rate));
    jump[j]+=1.5*(v.owner+v.neighbor);
  }
  check(raw>.1 && fixed<1.e-14,"affine transverse pressure");
  const auto motion=fit(patch,face.data(),4,jump.data());
  double volume=0.,pressure=0.;
  for(int j=0;j<4;++j) {
    const auto v=face[j];
    const auto g=respond(v,motion,jump[j]);
    check(std::abs(g.rate/v.area-1.5)<2.e-14,"constant normal acceleration");
    const double pf=8.-jump[j]+g.neighbor_drop;
    const double expected=8.+3.*v.y+5.*v.z-1.5*v.owner;
    pressure=std::max(pressure,std::abs(pf-expected));
    volume+=g.rate;
  }
  check(pressure<1.e-13 && std::abs(volume-1.5)<1.e-13,"shared traction");
  if(!rank) std::printf("affine_raw=%.9g affine_fixed=%.4g integrated_acceleration=%.9g traction_error=%.4g\n",
                        raw,fixed,volume,pressure);
}

// A coarse leaf (rank 0) abuts the eight children of a covered cell.
// The fine rank owns each interface quadrature once. Tiny allreduces
// stand in for the pressure halo and the equal-and-opposite return.
struct Operator {
  Patch patch{};
  Quad pieces=interface();
  double h=6.982/std::sqrt(bulk);
  V apply(const V& p) const {
    V local{},out{};
    if(!rank) local[0]=p[0]/bulk;
    else {
      std::array<double,4> jump{};
      for(int j=0;j<4;++j) jump[j]=p[0]-p[1+j];
      const auto t=fit(patch,pieces.data(),4,jump.data());
      for(int j=0;j<4;++j) {
        const double q=h*h*respond(pieces[j],t,jump[j]).rate;
        local[0]+=q;local[1+j]-=q;
      }
      for(int j=0;j<8;++j) {
        local[1+j]+=.125*p[1+j]/bulk;
        for(int bit:{1,2,4}) if(!(j&bit)) {
          const int other=j|bit;
          const double d=.25/(.25*(fine_rho(j)+fine_rho(other)));
          const double q=h*h*d*(p[1+j]-p[1+other]);
          local[1+j]+=q;local[1+other]-=q;
        }
      }
    }
    MPI_Allreduce(local.data(),out.data(),9,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    return out;
  }
};
void solve(const Operator& op) {
  const V truth{{.25,3.,-1.,.75,5.,.1,-3.,2.,4.}};
  const V test{{2.,1.,4.,3.,.5,2.,-5.,1.,.625}};
  const V b=op.apply(truth),a=op.apply(test);
  const double symmetry=std::abs(dot(truth,a)-dot(test,b));
  check(symmetry<1.e-14 && dot(truth,b)>0.,"operator symmetry");
  V one{};one.fill(1.);
  const auto constant=op.apply(one);
  check(std::abs(dot(constant,one)*bulk-2.)<2.e-14,"no covered storage");
  V x{},r=b,d=r;
  double rr=dot(r,r),first=rr;
  int it=0;
  while(rr>1.e-26*first && it<20) {
    const auto ad=op.apply(d);
    check(dot(d,ad)>0.,"SPD");
    const double alpha=rr/dot(d,ad);
    for(int i=0;i<9;++i) {x[i]+=alpha*d[i];r[i]-=alpha*ad[i];}
    const double previous=rr;rr=dot(r,r);
    for(int i=0;i<9;++i) d[i]=r[i]+rr/previous*d[i];
    ++it;
  }
  auto ax=op.apply(x);
  double error=0.;
  for(int i=0;i<9;++i) {ax[i]-=b[i];error=std::max(error,std::abs(x[i]-truth[i]));}
  const double residual=std::sqrt(dot(ax,ax)/first);
  if(!rank) std::printf("unknowns=9 storage=%.12g symmetry=%.4g iterations=%d true_rel=%.5g error=%.5g\n",
                         dot(constant,one)*bulk,symmetry,it,residual,error);
  check(residual<2.e-12 && error<2.e-10,"actual solve");
}

// Integrated rate, not a second reflux. Include a passive scalar,
// closure, pressure work, both signed donor contributions and volume.
void transfer(const Operator& op) {
  V change{},sum{},pack{};
  if(rank) {
    std::array<double,4> jump{};
    for(int j=0;j<4;++j) jump[j]=-4.*op.pieces[j].y;
    const auto t=fit(op.patch,op.pieces.data(),4,jump.data());
    for(int j=0;j<4;++j) {
      const auto f=op.pieces[j];
      const auto response=respond(f,t,jump[j]);
      const double p=100.-jump[j]+response.neighbor_drop;
      const double m=f.y>0.?1.:-1.;
      const double un=m/(m>0.?1.:fine_rho(j));
      const double y=m>0.?.9:.1;
      const double work=p*un;
      const double e=2.5*p*un+.5*m*un*un;
      const V v{{m,m*un+p,e+work,m*y,m*(1.-y),work,
                 std::max(m,0.),std::min(m,0.),un}};
      accumulate(f.area,v.data(),v.size(),pack.data());
      for(int k=0;k<9;++k) change[k]+=f.area*v[k];
    }
    MPI_Send(pack.data(),9,MPI_DOUBLE,0,490,MPI_COMM_WORLD);
  } else {
    MPI_Recv(pack.data(),9,MPI_DOUBLE,1,490,MPI_COMM_WORLD,MPI_STATUS_IGNORE);
    for(int k=0;k<9;++k) change[k]=-pack[k];
  }
  MPI_Allreduce(change.data(),sum.data(),9,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  double error=0.;
  for(double x:sum) error=std::max(error,std::abs(x));
  check(error<1.e-14 && pack[0]==0. && std::abs(pack[3]-.4)<1.e-14 &&
        std::abs(pack[4]+pack[3])<1.e-14 && pack[6]==.5 && pack[7]==-.5,"shared rates");
  const double loss=std::abs(pack[5]-100.*pack[8]);
  check(loss>.5,"pressure work covariance");
  if(!rank) std::printf("rates_balance=%.5g mass=%.5g Y=%.5g work=%.9g product_error=%.7g\n",
                         error,pack[0],pack[3],pack[5],loss);
}
}  // namespace

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int ranks{};
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  check(ranks==2,"two ranks");
  Operator op;
  check(prepare(op.pieces.data(),4,2,op.patch),"planar patch");
  affine(op.patch,op.pieces);
  solve(op);
  transfer(op);
  MPI_Finalize();
}
