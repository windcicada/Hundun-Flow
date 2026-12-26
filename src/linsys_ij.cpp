// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "linsys_ij_detail.hpp"

#ifdef HUNDUN_COAST_IJ
#include "io_coast_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <vector>

namespace hundun::detail {
namespace {

// ABI of the COAST MPICH libHYPRE.so.302 build. It exports the C API
// without development headers. Global indices are 64 bit, row counts
// are 32 bit, and the matrix and Krylov vectors are real double.
using Index = long long;
using Handle = void*;
using Operation = int (*)(Handle,Handle,Handle,Handle);
static_assert(sizeof(MPI_Comm)==4 && sizeof(Index)==8 && sizeof(int)==4 && sizeof(double)==8);
constexpr int parcsr = 5555;
constexpr int convergence_flag = 256;

extern "C" {
int HYPRE_Initialized();
int HYPRE_Initialize();
int HYPRE_ClearAllErrors();
int HYPRE_IJMatrixCreate(MPI_Comm,Index,Index,Index,Index,Handle*);
int HYPRE_IJMatrixSetObjectType(Handle,int);
int HYPRE_IJMatrixSetRowSizes(Handle,const int*);
int HYPRE_IJMatrixInitialize(Handle);
int HYPRE_IJMatrixSetValues(Handle,int,int*,const Index*,const Index*,const double*);
int HYPRE_IJMatrixAssemble(Handle);
int HYPRE_IJMatrixGetObject(Handle,Handle*);
int HYPRE_IJMatrixDestroy(Handle);
int HYPRE_IJVectorCreate(MPI_Comm,Index,Index,Handle*);
int HYPRE_IJVectorSetObjectType(Handle,int);
int HYPRE_IJVectorInitialize(Handle);
int HYPRE_IJVectorSetValues(Handle,int,const Index*,const double*);
int HYPRE_IJVectorAssemble(Handle);
int HYPRE_IJVectorGetObject(Handle,Handle*);
int HYPRE_IJVectorGetValues(Handle,int,const Index*,double*);
int HYPRE_IJVectorDestroy(Handle);
int HYPRE_BoomerAMGCreate(Handle*);
int HYPRE_BoomerAMGSetTol(Handle,double);
int HYPRE_BoomerAMGSetMaxIter(Handle,int);
int HYPRE_BoomerAMGSetup(Handle,Handle,Handle,Handle);
int HYPRE_BoomerAMGSolve(Handle,Handle,Handle,Handle);
int HYPRE_BoomerAMGDestroy(Handle);
int HYPRE_ParCSRGMRESCreate(MPI_Comm,Handle*);
int HYPRE_ParCSRGMRESSetKDim(Handle,int);
int HYPRE_ParCSRGMRESSetTol(Handle,double);
int HYPRE_ParCSRGMRESSetMaxIter(Handle,int);
int HYPRE_ParCSRGMRESSetLogging(Handle,int);
int HYPRE_ParCSRGMRESSetPrecond(Handle,Operation,Operation,Handle);
int HYPRE_ParCSRGMRESSetup(Handle,Handle,Handle,Handle);
int HYPRE_ParCSRGMRESSolve(Handle,Handle,Handle,Handle);
int HYPRE_ParCSRGMRESGetNumIterations(Handle,int*);
int HYPRE_ParCSRGMRESGetFinalRelativeResidualNorm(Handle,double*);
int HYPRE_ParCSRGMRESDestroy(Handle);
}

// Krylov storage is destroyed before the IJ matrix and its input vectors.
struct Krylov {
  Handle solver{};
  ~Krylov() { if(solver)HYPRE_ParCSRGMRESDestroy(solver); }
};

int keep_setup(Handle,Handle,Handle,Handle) { return 0; }

int apply_first(Handle data,Handle,Handle r,Handle z) {
  auto& first=*static_cast<IjHierarchy*>(data);
  return HYPRE_BoomerAMGSolve(first.amg,first.fine,r,z);
}

struct Matrix {
  std::vector<Index> ids, cols;
  std::vector<int> widths;
  std::vector<double> values, rhs;

  explicit Matrix(int n) : ids(n), widths(n), rhs(n) {
    cols.reserve(7*std::size_t(n));
    values.reserve(cols.capacity());
  }

  // Only a closed *local* Neumann component gets a pressure reference.
  // An off-rank link or a nonzero row sum disqualifies its whole component.
  int pin() {
    const int n=int(ids.size());
    std::vector<int> parent(n);
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int i) {
      while (parent[i]!=i) {
        parent[i]=parent[parent[i]];
        i=parent[i];
      }
      return i;
    };
    std::vector<unsigned char> closed(n,1);
    constexpr double eps=8*std::numeric_limits<float>::epsilon();
    for (int i=0, p=0; i<n; p+=widths[i++]) {
      double sum=values[p];
      for (int j=p+1; j<p+widths[i]; ++j) {
        sum+=values[j];
        const Index other=cols[j]-ids.front();
        if (other<0 || other>=n) {
          closed[i]=0;
        } else {
          const int a=root(i), b=root(int(other));
          parent[std::max(a,b)]=std::min(a,b);
        }
      }
      if (std::abs(sum)>eps*values[p]) closed[i]=0;
    }
    for (int i=0; i<n; ++i)
      if (!closed[i]) closed[root(i)]=0;
    int count=0;
    for (int i=0, p=0; i<n; p+=widths[i++]) {
      if (parent[i]!=i || !closed[i]) continue;
      std::fill_n(values.data()+p+1,widths[i]-1,0.);
      rhs[i]=0.;
      ++count;
    }
    return count;
  }
};

bool run(CoastBlock& a, Matrix& m, int cap, std::vector<double>& x,
         int& iterations, double& relative, int& status,
         IjHierarchy* hierarchy, int correction) {
  const int n=int(m.ids.size());
  const Index first=m.ids.front(), last=m.ids.back();
  // Match collective call order even for a rank-local IJ error.
  auto ok=[&](int code) {
    int error=0;
    if (MPI_Allreduce(&code,&error,1,MPI_INT,MPI_BOR,a.comm)!=MPI_SUCCESS || error) {
      if (!a.rank) std::fprintf(stderr,"IJ pressure solver failed, code=%d\n",error);
      return false;
    }
    return true;
  };
  if (!ok(HYPRE_Initialized() ? 0 : HYPRE_Initialize())) return false;
  HYPRE_ClearAllErrors();
  const bool reuse=hierarchy && correction>0;
  IjHierarchy current;
  auto& s=hierarchy && !reuse ? *hierarchy : current;
  Krylov k;
  s.first=first;
  s.last=last;
  Handle op{}, b{}, y{};
  if (!ok(HYPRE_IJMatrixCreate(a.comm,first,last,first,last,&s.matrix)) ||
      !ok(HYPRE_IJMatrixSetObjectType(s.matrix,parcsr)) ||
      !ok(HYPRE_IJMatrixSetRowSizes(s.matrix,m.widths.data())) ||
      !ok(HYPRE_IJMatrixInitialize(s.matrix)) ||
      !ok(HYPRE_IJMatrixSetValues(s.matrix,n,m.widths.data(),m.ids.data(),
                                  m.cols.data(),m.values.data())) ||
      !ok(HYPRE_IJMatrixAssemble(s.matrix)) ||
      !ok(HYPRE_IJMatrixGetObject(s.matrix,&op))) return false;
  auto vector=[&](Handle& v, Handle& object, const double* data) {
    return ok(HYPRE_IJVectorCreate(a.comm,first,last,&v)) &&
           ok(HYPRE_IJVectorSetObjectType(v,parcsr)) &&
           ok(HYPRE_IJVectorInitialize(v)) &&
           ok(HYPRE_IJVectorSetValues(v,n,m.ids.data(),data)) &&
           ok(HYPRE_IJVectorAssemble(v)) &&
           ok(HYPRE_IJVectorGetObject(v,&object));
  };
  if (!vector(s.rhs,b,m.rhs.data()) || !vector(s.x,y,x.data())) return false;
  s.fine=op;
  if (!reuse && (!ok(HYPRE_BoomerAMGCreate(&s.amg)) ||
                 !ok(HYPRE_BoomerAMGSetTol(s.amg,0.)) ||
                 !ok(HYPRE_BoomerAMGSetMaxIter(s.amg,1)))) return false;
  // Only the preconditioner sees the initial operator. The Krylov matrix,
  // RHS, zero initial guess and residual check all use this correction.
  if (!ok(HYPRE_ParCSRGMRESCreate(a.comm,&k.solver)) ||
      !ok(HYPRE_ParCSRGMRESSetKDim(k.solver,50)) ||
      !ok(HYPRE_ParCSRGMRESSetTol(k.solver,1.e-10)) ||
      !ok(HYPRE_ParCSRGMRESSetMaxIter(k.solver,cap)) ||
      !ok(HYPRE_ParCSRGMRESSetLogging(k.solver,1)) ||
      !ok(HYPRE_ParCSRGMRESSetPrecond(k.solver,reuse ? apply_first : HYPRE_BoomerAMGSolve,
                                      reuse ? keep_setup : HYPRE_BoomerAMGSetup,
                                      reuse ? static_cast<Handle>(hierarchy) : s.amg)) ||
      !ok(HYPRE_ParCSRGMRESSetup(k.solver,op,b,y))) return false;
  if(hierarchy && !a.rank)std::printf("IJ hierarchy correction=%d setup=%d\n",correction+1,int(!reuse));
  status=HYPRE_ParCSRGMRESSolve(k.solver,op,b,y);
  HYPRE_ClearAllErrors();
  // COAST allows a Krylov iteration-limit candidate to reach the
  // independent pressure residual check. All other errors are fatal.
  // Record a limit on any rank, including when rank zero converged.
  const int local_status=status;
  if (MPI_Allreduce(&local_status,&status,1,MPI_INT,MPI_BOR,a.comm)!=MPI_SUCCESS ||
      (status & ~convergence_flag)) {
    if (!a.rank) std::fprintf(stderr,"IJ pressure solve failed, code=%d\n",status);
    return false;
  }
  return ok(HYPRE_ParCSRGMRESGetNumIterations(k.solver,&iterations)) &&
         ok(HYPRE_ParCSRGMRESGetFinalRelativeResidualNorm(k.solver,&relative)) &&
         ok(HYPRE_IJVectorGetValues(s.x,n,m.ids.data(),x.data()));
}

}  // namespace

IjHierarchy::~IjHierarchy() {
  if(amg)HYPRE_BoomerAMGDestroy(amg);
  if(x)HYPRE_IJVectorDestroy(x);
  if(rhs)HYPRE_IJVectorDestroy(rhs);
  if(matrix)HYPRE_IJMatrixDestroy(matrix);
  if(amg || x || rhs || matrix)HYPRE_ClearAllErrors();
}

PdfResult solve_ij(CoastBlock& a, const PdfRow* rows, float* x, const float* volume,
                   const int* fluid, float tol, int cap,
                   const PressureFaces* faces, float* tail,
                   IjHierarchy* hierarchy, int correction) {
  constexpr float failure=std::numeric_limits<float>::infinity();
  PdfResult result{0,failure,failure,false};
  auto& comm=a.linear();
  const float scale=a.f("rnorm")[3];
  const bool ready=bool(faces)==bool(tail) && !a.compress_row() && rows && x && volume && fluid &&
      a.nx>0 && a.ny>0 && a.nz>0 && a.small>0 && std::isfinite(a.small) &&
      cap>0 && tol>=0 && std::isfinite(tol) && scale>0 && std::isfinite(scale) &&
      double(a.nx+2.)*(a.ny+2.)*(a.nz+2.)<=std::numeric_limits<int>::max()/7;
  if (comm.minimum(ready ? 1.f : 0.f)==0.f) return result;
  const int sy=a.nx+2, sz=sy*(a.ny+2), size=sz*(a.nz+2), n=a.nx*a.ny*a.nz;
  const int steps[6]={-1,1,-sy,sy,-sz,sz};
  auto each=[&](auto visit) {
    int i=0;
    for (int k=1; k<=a.nz; ++k)
      for (int j=1; j<=a.ny; ++j)
        for (int l=1; l<=a.nx; ++l) visit(i++,k*sz+j*sy+l);
  };

  const Index count=n;
  Index first=0;
  if (MPI_Exscan(&count,&first,1,MPI_LONG_LONG_INT,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return result;
  if (!a.rank) first=0;
  // A single float loses consecutive global row IDs above 2^24. The
  // two exact limbs use the same directed halo map as pressure vectors.
  constexpr Index base=65536;
  const bool valid=!hierarchy || (correction==0 ? !hierarchy->matrix :
      hierarchy->amg && hierarchy->fine && hierarchy->first==first && hierarchy->last==first+n-1);
  if (comm.minimum(valid && first>=0 && first+n<=(Index(1)<<40) ? 1.f : 0.f)==0.f) return result;
  Matrix matrix(n);
  std::vector<float> high(size,-1.f), low(size,-1.f);
  each([&](int i,int q) {
    const Index id=first+i;
    matrix.ids[i]=id;
    high[q]=float(id/base);
    low[q]=float(id%base);
  });
  comm.exchange(high.data());
  comm.exchange(low.data());

  double stats[5]{};
  float peak=0;
  each([&](int i,int q) {
    const auto& r=rows[q];
    const float v=std::abs(volume[q]), rhs=v*r.rhs;
    double diag=v*r.center;
    const bool physical=faces && fluid[q]==1;
    if (physical) {
      diag=faces[q].fixed;
      for (float k:faces[q].link) diag+=k;
      if (diag==0. && rhs==0.f) diag=v;
    }
    if (!(v>a.small && diag>0 &&
          std::isfinite(diag) && std::isfinite(rhs))) peak=failure;
    peak=std::max(peak,std::abs(rhs)/(v+a.small));
    matrix.rhs[i]=rhs;
    matrix.widths[i]=1;
    matrix.cols.push_back(matrix.ids[i]);
    matrix.values.push_back(diag);
    const float links[6]={r.xm,r.xp,r.ym,r.yp,r.zm,r.zp};
    double sum=diag;
    for (int j=0; j<6; ++j) {
      const int p=q+steps[j];
      const float value=physical ? -faces[q].link[j] : -v*links[j];
      if (physical && (value>0.f || (value!=0.f && high[p]<0.f))) peak=failure;
      if (!std::isfinite(value)) peak=failure;
      // A physical pressure outlet has no column and a prescribed zero
      // increment. Its face term remains in the diagonal.
      if (value==0.f || high[p]<0.f) continue;
      matrix.cols.push_back(Index(high[p])*base+Index(low[p]));
      matrix.values.push_back(value);
      sum+=value;
      ++matrix.widths[i];
    }
    if (fluid[q]==1) {
      stats[0]+=rhs;
      stats[1]+=std::abs(rhs);
      stats[2]+=sum;
      stats[3]+=std::abs(sum);
      stats[4]+=physical && faces[q].fixed>0.f;
    }
  });
  if (MPI_Allreduce(MPI_IN_PLACE,stats,5,MPI_DOUBLE,MPI_SUM,a.comm)!=MPI_SUCCESS) return result;
  if (!a.rank)
    std::printf("IJ rows rhs=%.12g L1=%.12g row_sum=%.12g row_L1=%.12g fixed_cells=%.0f\n",
                stats[0],stats[1],stats[2],stats[3],stats[4]);
  result.initial=comm.maximum(peak);
  if (!std::isfinite(result.initial)) return result;
  int references=a.acoustic ? 0 : matrix.pin();
  // A verified connected Neumann domain needs one datum. Constrain an
  // outlet increment in the solve, then verify its original row as well.
  if (!a.acoustic && a.liquid && faces && a.pressure_reference>=0) {
    int pos=0;
    each([&](int i,int q) {
      if (q==a.pressure_reference) {
        std::fill_n(matrix.values.data()+pos+1,matrix.widths[i]-1,0.);
        matrix.rhs[i]=0.;
        ++references;
      }
      pos+=matrix.widths[i];
    });
  }
  int total=0;
  if (MPI_Allreduce(&references,&total,1,MPI_INT,MPI_SUM,a.comm)!=MPI_SUCCESS)
    return result;
  std::vector<double> solution(n,0.);
  int iterations=0, status=0;
  double relative=0;
  if (!run(a,matrix,cap,solution,iterations,relative,status,hierarchy,correction)) return result;
  if (comm.minimum(iterations>=0 && iterations<=cap &&
                   std::isfinite(relative) && relative>=0 ? 1.f : 0.f)==0.f) return result;
  result.iterations=unsigned(iterations);

  // Check the unpinned equation. A small pressure gradient can be
  // lost on rounding a large increment. Carry its low part through
  // the same halo and difference operations used by the projection.
  std::vector<float> candidate(size);
  if (tail) std::fill_n(tail,size,0.f);
  peak=0.f;
  each([&](int i,int q) {
    const float value=float(solution[i]);
    if (!std::isfinite(value)) peak=failure;
    if (fluid[q]==1) {
      candidate[q]=value;
      if (tail) tail[q]=float(solution[i]-value);
    }
  });
  // The spray projection forwards the residual halo to its second
  // exchange. Include the edge donors used by the corner routes.
  comm.transfer(candidate.data(),1,1,a.liquid!=nullptr);
  if (tail) comm.transfer(tail,1,1,a.liquid!=nullptr);
  float rounded=0.f;
  each([&](int,int q) {
    const auto& r=rows[q];
    const float v=std::abs(volume[q]);
    double residual=double(v*r.rhs)-double(v*r.center)*candidate[q];
    const float links[6]={r.xm,r.xp,r.ym,r.yp,r.zm,r.zp};
    if (faces && fluid[q]==1) {
      const auto action=[&](const float* field) {
        double value=double(faces[q].fixed)*field[q];
        for (int j=0;j<6;++j)
          value+=faces[q].link[j]*(double(field[q])-field[q+steps[j]]);
        return value;
      };
      residual=double(v*r.rhs)-action(candidate.data());
      rounded=std::max(rounded,float(std::abs(residual)/(v+a.small)));
      residual-=action(tail);
    } else {
      for (int j=0; j<6; ++j)
        residual+=double(v*links[j])*candidate[q+steps[j]];
    }
    const float error=std::abs(float(residual))/(v+a.small);
    peak=std::isfinite(error) ? std::max(peak,error) : failure;
  });
  if (tail) {
    rounded=comm.maximum(rounded)/std::max(scale,a.small);
    if (!a.rank) std::printf("IJ rounded_pressure_error=%.9e\n",rounded);
  }
  result.error=comm.maximum(peak)/std::max(scale,a.small);
  result.valid=std::isfinite(result.error) && result.error<=tol;
  if (!a.rank)
    std::fprintf(stdout,"IJ pressure GMRES(50) AMG references=%d shift=0 status=%d "
                 "iterations=%d relative_L2=%.9e initial=%.9e error=%.9e tol=%.9e\n",
                 total,status,iterations,relative,result.initial,result.error,tol);
  if (result.valid) std::copy(candidate.begin(),candidate.end(),x);
  return result;
}

}  // namespace hundun::detail
#endif
