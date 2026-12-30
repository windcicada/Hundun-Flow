// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "linsys_state_detail.hpp"
#include "mpi_face_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail::metric {

// Integrated rows in Block::each wet order, after physical face elimination.
// A x = diagonal*xP - sum(neighbor[s]*xQ); s = -i,+i,-j,+j,-k,+k.
struct BlockRow {
  double diagonal{};
  std::array<double,6> neighbor{};
};

// One collective plan per fixed grid, built after Interface::connect.
// Owns the compact stencil and buffers, never retains the caller's rows.
// Destroy before MPI_Finalize. A change of partition or mask needs a new plan.
class BlockLinear {
  struct Peer { int rank, start, count; };
  struct Trace { int row, side; };
  static constexpr int boundary=-1, remote=-2;
  MPI_Comm comm_=MPI_COMM_NULL;
  std::vector<std::array<int,6>> columns_;
  std::vector<Peer> peers_;
  std::vector<Trace> trace_;
  std::vector<double> send_,receive_,inverse_,vectors_,scalars_;
  std::vector<MPI_Request> requests_;
  SolverWorkspace workspace_;
  ReductionEngine reductions_;
  PlanFingerprint topology_{},revision_{};
  int extent_{};

  template<class T>
  BasicFieldView<T> view(T* data,FieldId id,int n,std::uint8_t components=1) const {
    BasicFieldView<T> v{};
    v.base=data;
    v.interior={n,1,1};
    v.components=components;
    v.stride_y=v.stride_z=v.component_stride=n;
    v.field=id;
    v.revision=revision_+1;
    v.storage_identity=id<=2 ? 1 : id;
    v.revision_domain=topology_;
    return v;
  }

  void stencil(MPI_Comm comm,const Block& b,const Interface& join,
               const std::vector<int>& wet) {
    std::vector<int> ordinal(b.wet.size(),boundary);
    std::size_t n=0;
    int valid=1;
    auto hash=linear_hash_mix(kLinearFnvOffset,join.rank);
    for (int d:b.n) hash=linear_hash_mix(hash,d);
    b.each([&](int p,int,int,int) {
      if (!b.wet[p]) return;
      if (n>=wet.size() || wet[n]!=p) valid=0;
      hash=linear_hash_mix(hash,p);
      ordinal[p]=int(n++);
    });
    if (n!=wet.size()) valid=0;
    // The connected interface already pairs cells in peer order, even if
    // the two blocks use different local axes. Drop both ends of dry links.
    for (const auto& e:join.links) {
      const int q=e.cell+b.step(e.side);
      if (!b.wet[e.cell] || !b.wet[q]) continue;
      if (peers_.empty() || peers_.back().rank!=e.peer)
        peers_.push_back({e.peer,int(trace_.size()),0});
      ++peers_.back().count;
      trace_.push_back({ordinal[e.cell],e.side});
      ordinal[q]=remote;
      for (int v:{e.cell,e.side,e.peer,e.other}) hash=linear_hash_mix(hash,v);
    }
    MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,comm);
    if (!valid) throw std::invalid_argument("wet list differs from block order");
    MPI_Allreduce(MPI_IN_PLACE,&hash,1,MPI_UINT64_T,MPI_BXOR,comm);
    topology_=finish_linear_hash(hash);
    columns_.resize(n);
    for (std::size_t i=0;i<n;++i)
      for (int s=0;s<6;++s) columns_[i][s]=ordinal[wet[i]+b.step(s)];
    send_.resize(trace_.size());
    receive_.resize(trace_.size());
    requests_.resize(2*peers_.size());
  }

  Status check(const std::vector<BlockRow>& rows,std::size_t n,bool distinct,
               bool jacobi) {
    bool valid=distinct && n==columns_.size() && rows.size()==n;
    for (std::size_t i=0;valid && i<n;++i) {
      const auto& row=rows[i];
      valid=std::isfinite(row.diagonal);
      if (jacobi) {
        if (!valid || row.diagonal==0.) { valid=false; break; }
        inverse_[i]=1./row.diagonal;
        valid=std::isfinite(inverse_[i]);
      }
      for (int s=0;s<6;++s)
        valid=valid && std::isfinite(row.neighbor[s])
              && (columns_[i][s]!=boundary || row.neighbor[s]==0.);
    }
    return reductions_.consensus(valid ? Status{} : Status{StatusCode::invalid_plan});
  }

  // Only adjacent wet faces communicate. Local terms use the caller's
  // integrated coefficients directly, including across unequal volumes.
  Status product(const BlockRow* a,const double* x,double* y) noexcept {
    std::size_t k=0;
    for (const auto& p:peers_)
      MPI_Irecv(receive_.data()+p.start,p.count,MPI_DOUBLE,p.rank,0,comm_,&requests_[k++]);
    for (std::size_t f=0;f<trace_.size();++f) send_[f]=x[trace_[f].row];
    for (const auto& p:peers_)
      MPI_Isend(send_.data()+p.start,p.count,MPI_DOUBLE,p.rank,0,comm_,&requests_[k++]);
    bool finite=true;
    for (std::size_t i=0;i<columns_.size();++i) {
      double sum=a[i].diagonal*x[i];
      for (int s=0;s<6;++s) {
        const int q=columns_[i][s];
        if (q>=0) sum-=a[i].neighbor[s]*x[q];
      }
      y[i]=sum;
      finite=finite && std::isfinite(sum);
    }
    if (k && MPI_Waitall(int(k),requests_.data(),MPI_STATUSES_IGNORE)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure};
    for (std::size_t f=0;f<trace_.size();++f) {
      const auto t=trace_[f];
      y[t.row]-=a[t.row].neighbor[t.side]*receive_[f];
      finite=finite && std::isfinite(y[t.row]);
    }
    return finite ? Status{} : Status{StatusCode::numerical_failure};
  }

  struct Matrix final : LinearOperator {
    BlockLinear& plan;
    const BlockRow* rows;
    LinearIdentity identity;
    Matrix(BlockLinear& p,const BlockRow* a,LinearIdentity id)
        :plan(p),rows(a),identity(id) {}
    LinearOperatorCertificate certificate() const noexcept override {
      return {identity,plan.topology_,{plan.extent_,1,1},LinearOperatorClass::nonsymmetric};
    }
    Status apply(FieldView x,FieldView y) const noexcept override {
      // Krylov requires a nonempty field even on a wholly dry rank.
      if (plan.columns_.empty()) { y.base[0]=x.base[0]; return {}; }
      return plan.product(rows,x.base,y.base);
    }
  };

  struct Jacobi final : LinearPreconditioner {
    const std::vector<double>& inverse;
    LinearIdentity identity;
    Jacobi(const std::vector<double>& d,LinearIdentity id):inverse(d),identity(id) {}
    LinearPreconditionerCertificate certificate() const noexcept override {
      return {identity,identity.hierarchy,LinearPreconditionerClass::fixed_general};
    }
    Status apply(ConstFieldView x,FieldView y,std::uint32_t) noexcept override {
      for (std::size_t i=0;i<inverse.size();++i) {
        y.base[i]=inverse[i]*x.base[i];
        if (!std::isfinite(y.base[i])) return {StatusCode::numerical_failure};
      }
      return {};
    }
  };

 public:
  BlockLinear(MPI_Comm comm,const Block& b,const Interface& join,
              const std::vector<int>& wet) {
    stencil(comm,b,join,wet);
    extent_=std::max(1,int(wet.size()));
    inverse_.resize(extent_,1.);
    LinearWorkspaceRequirements req;
    auto status=make_linear_workspace_requirements(LinearAlgorithm::bicgstab,
        {extent_,1,1},0,0,ReductionMode::mpi_allreduce,topology_,req);
    if (!status) throw std::runtime_error("invalid block Krylov extent");
    vectors_.resize(std::size_t(extent_)*req.vector_slots);
    scalars_.resize(req.scalar_doubles);
    status=ReductionEngine::compile(comm,req.reduction_mode,req.reduction_capacity,reductions_);
    if (!status) throw std::runtime_error("cannot prepare block reductions");
    status=SolverWorkspace::bind(req,view(vectors_.data(),1,extent_,req.vector_slots),
        view(scalars_.data(),2,int(scalars_.size())),workspace_);
    if (!reductions_.consensus(status) || MPI_Comm_dup(comm,&comm_)!=MPI_SUCCESS)
      throw std::runtime_error("cannot prepare block workspace or communication");
  }
  BlockLinear(const BlockLinear&)=delete;
  BlockLinear& operator=(const BlockLinear&)=delete;
  ~BlockLinear() { if (comm_!=MPI_COMM_NULL) MPI_Comm_free(&comm_); }

  Status apply(const std::vector<BlockRow>& rows,const std::vector<double>& x,
               std::vector<double>& y) {
    const auto status=check(rows,x.size(),&x!=&y,false);
    if (!status) return status;
    y.resize(x.size());
    return reductions_.consensus(product(rows.data(),x.data(),y.data()));
  }

  // x is an initial guess in wet order. Return the actual Krylov report;
  // the caller selects the tolerances, iteration budget and optional audit.
  LinearSolveResult solve(const std::vector<BlockRow>& rows,const std::vector<double>& rhs,
                          std::vector<double>& x,LinearSolveControl control,
                          LinearConvergenceAudit* audit=nullptr) {
    const auto status=check(rows,rhs.size(),&rhs!=&x && rhs.size()==x.size(),true);
    if (!status) { LinearSolveResult result; result.status=status; return result; }
    const auto numeric=++revision_;
    const LinearIdentity id{topology_,numeric,finish_linear_hash(linear_hash_mix(topology_,1)),
        workspace_.fingerprint(),finish_linear_hash(linear_hash_mix(topology_,numeric))};
    Matrix matrix(*this,rows.data(),id);
    Jacobi pc(inverse_,id);
    const double zero=0.;
    double dummy=0.;
    LinearSolveInvocation call{view(rhs.empty()?&zero:rhs.data(),3,extent_),
        view(x.empty()?&dummy:x.data(),4,extent_),id,control,audit};
    return solve_bicgstab(matrix,pc,call,workspace_,reductions_);
  }
};

}  // namespace hundun::detail::metric
