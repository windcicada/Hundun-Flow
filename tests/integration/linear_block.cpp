// SPDX-License-Identifier: Apache-2.0
#include "linsys_block_detail.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace {
using namespace hundun;
using namespace hundun::detail::metric;
constexpr int nx=6, ny=6, nz=4, count=nx*ny*nz;
using Field=std::array<double,count>;

int id(int i,int j,int k) { return (k-1)*nx*ny+(j-1)*nx+i-1; }
bool active(int p) { return p>=0 && p<count && p!=3 && p!=20 && p!=98; }

// Independent reference in global i,j,k coordinates, with no block offsets.
BlockRow equation(int p,int pass) {
  const int i=p%nx, j=p/nx%ny, k=p/(nx*ny);
  const bool inside[]={i>0,i+1<nx,j>0,j+1<ny,k>0,k+1<nz};
  const int shift[]={-1,1,-nx,nx,-nx*ny,nx*ny};
  BlockRow row{};
  row.diagonal=5.+.03125*(p%7)+pass;
  for (int s=0;s<6;++s)
    if (inside[s] && active(p+shift[s]))
      row.neighbor[s]=(2+s+(p%3))*.0625;
  return row;
}
double reference(int p,const Field& v,int pass) {
  auto row=equation(p,pass);
  const int shift[]={-1,1,-nx,nx,-nx*ny,nx*ny};
  double sum=row.diagonal*v[p];
  for(int s=0;s<6;++s)
    if(row.neighbor[s]!=0.) sum-=row.neighbor[s]*v[p+shift[s]];
  return sum;
}

// Check that the optional application audit sees the true original equation.
struct Audit final : LinearConvergenceAudit {
  LinearConvergenceAuditCertificate certificate() const noexcept override {
    return {719};
  }
  Status evaluate(ConstFieldView,ConstFieldView r,ReductionEngine& reductions,
                  LinearConvergenceAuditResult& out) noexcept override {
    double peak{};
    for (int i=0;i<r.interior.x;++i) peak=std::max(peak,std::abs(r.base[i]));
    auto status=reductions.checked_max({&peak,1},{&out.metric,1});
    out.unscaled_metric=out.metric;
    out.limit=1.e-10;
    out.accepted=out.metric<=out.limit;
    return status;
  }
};

bool run(MPI_Comm comm,std::array<Field,2>& solutions) {
  int rank{},size{};
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);
  if(size>3) return false;
  const int h=size==1?ny:ny/2;
  Block grid({nx,h,nz});
  Interface join;
  std::vector<int> wet,global;
  // The optional third slab is entirely dry. Adjacent slabs have unequal
  // wet counts, and there is a dry cell immediately across the MPI face.
  for(int k=0;k<=nz;++k)
    for(int j=0;j<=h;++j)
      for(int i=0;i<=nx;++i) {
        const double t=j+rank*h+k;
        grid.node[grid.index(i,j,k)]={3*i-4*t,4*i+3*t,5.*k};
      }
  grid.each([&](int p,int i,int j,int k){
    const int g=id(i,j+rank*h,k);
    grid.centre[p]=midpoint(grid.quad(p,0));
    grid.centre[p].x+=1.5;
    grid.centre[p].y+=2.;
    if(j==1 && rank>0) {
      grid.site[p+grid.step(2)]=Site::exterior;
      join.links.push_back({p,2,rank-1,grid.index(i,h,k)});
    }
    if(j==h && rank+1<size) {
      grid.site[p+grid.step(3)]=Site::exterior;
      join.links.push_back({p,3,rank+1,grid.index(i,1,k)});
    }
    if(j+rank*h>ny || !active(g)) return;
    grid.wet[p]=1;
    wet.push_back(p);
    global.push_back(g);
  });
  if(rank==0) std::reverse(join.links.begin(),join.links.end());
  join.connect(comm,grid);
  BlockLinear matrix(comm,grid,join,wet);
  std::vector<BlockRow> rows(wet.size());
  std::vector<double> b(wet.size()),x(wet.size()),y(wet.size());
  const std::size_t expected=size==1?141:(rank==0?71:(rank==1?70:0));
  bool good=wet.size()==expected;
  for(int pass=0;pass<2;++pass) {
    Field& solution=solutions[pass];
    Field exact{};
    for(int g=0;g<count;++g) if(active(g))
      exact[g]=(3+(g*37%71)-pass*9)*.03125;
    for(std::size_t i=0;i<wet.size();++i) {
      rows[i]=equation(global[i],pass);
      b[i]=reference(global[i],exact,pass);
      x[i]=exact[global[i]];
    }
    auto status=matrix.apply(rows,x,y);
    double defect{},cross{};
    for(std::size_t i=0;i<wet.size();++i) {
      defect=std::max(defect,std::abs(b[i]-y[i]));
      if(global[i]/nx%ny==ny/2-1)
        cross+=std::abs(exact[global[i]+nx]*rows[i].neighbor[3]);
      x[i]=pass?.25:0.;
    }
    MPI_Allreduce(MPI_IN_PLACE,&defect,1,MPI_DOUBLE,MPI_MAX,comm);
    MPI_Allreduce(MPI_IN_PLACE,&cross,1,MPI_DOUBLE,MPI_SUM,comm);
    Audit audit;
    const LinearSolveControl control{1.e-13,1.e-13,80,4,0};
    const auto result=matrix.solve(rows,b,x,control,pass?&audit:nullptr);
    solution.fill(0.);
    for(std::size_t i=0;i<wet.size();++i) solution[global[i]]=x[i];
    MPI_Allreduce(MPI_IN_PLACE,solution.data(),count,MPI_DOUBLE,MPI_SUM,comm);
    double error{},residual{};
    for(int g=0;g<count;++g) if(active(g)) {
      error=std::max(error,std::abs(solution[g]-exact[g]));
      const double r=reference(g,exact,pass)-reference(g,solution,pass);
      residual+=r*r;
    }
    residual=std::sqrt(residual);
    good=good && status && result.status && result.iterations>0 && cross>0.
        && result.preconditioner_applies>0 && result.true_residual_criterion_valid
        && (!pass || result.convergence_audits>0) && defect==0. && error<1.e-11
        && residual<=result.true_residual_limit
        && std::abs(result.final_true_residual-residual)<1.e-13;
    if(rank==0 && (comm==MPI_COMM_WORLD || !good))
      std::cout<<std::setprecision(17)<<"ranks="<<size<<" pass="<<pass
          <<" status="<<int(result.status.code)<<"/"<<result.status.detail
          <<" it="<<result.iterations<<" jacobi="<<result.preconditioner_applies
          <<" audit="<<result.convergence_audits<<" Aerr="<<defect
          <<" cross="<<cross<<" err="<<error<<" true="<<result.final_true_residual
          <<" independent="<<residual<<" limit="<<result.true_residual_limit<<'\n';
  }
  // A changed, spatially varying diagonal must have its own inverse.
  // With Jacobi this system is the identity and must finish in one step.
  for(std::size_t i=0;i<wet.size();++i) {
    rows[i]={double(1<<(global[i]%8)),{}};
    b[i]=rows[i].diagonal;
    x[i]=0.;
  }
  const auto diagonal=matrix.solve(rows,b,x,{1.e-13,1.e-13,1,1,0});
  for(double v:x) good=good && v==1.;
  if(!rank && comm==MPI_COMM_WORLD)
    std::cout<<"diagonal_it="<<diagonal.iterations<<" residual="<<diagonal.final_true_residual<<'\n';
  return good && diagonal.status && diagonal.iterations==1 && diagonal.final_true_residual==0.;
}
}  // namespace

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank{},ok=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  try {
    std::array<Field,2> serial{},distributed{};
    const bool local=run(MPI_COMM_SELF,serial);
    const bool collective=run(MPI_COMM_WORLD,distributed);
    double diff{};
    for(int p=0;p<2;++p)
      for(int g=0;g<count;++g)
        diff=std::max(diff,std::abs(serial[p][g]-distributed[p][g]));
    ok=local && collective && diff<1.e-11;
    MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
    if(!rank) std::cout<<"single_distributed="<<diff<<" pass="<<ok<<'\n';
  } catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    MPI_Abort(MPI_COMM_WORLD,2);
  }
  MPI_Finalize();
  return ok?0:1;
}
