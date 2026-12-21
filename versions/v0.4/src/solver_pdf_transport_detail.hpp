// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "solver_mode_detail.hpp"
#include "solver_pdf_assembly_detail.hpp"
#include "solver_pdf_reference_detail.hpp"

#include <limits>
#include <vector>

namespace hundun::v04::detail {

struct PdfTrace {
  void begin(PdfEquation) const {}
  void face(int,int,float) const {}
  void row(int,int,float,const PdfRow&,const PdfRow&,const PdfRow&) const {}
  void end(PdfResult) const {}
  void solution(int,float) const {}
};

// The mesh has two layers for the limiter. The linear solver and the
// ordinary halo exchange use one. Preserve the second layer of every field.
struct PdfLayout {
  int nx, ny, nz;
  int cells() const { return (nx+4)*(ny+4)*(nz+4); }
  int compact() const { return (nx+2)*(ny+2)*(nz+2); }
  int cell(int i, int j, int k) const {
    return i+2+(nx+4)*(j+2+(ny+4)*(k+2));
  }
  template<class Visit>
  void each(int halo, Visit visit) const {
    for (int k=-halo; k<nz+halo; ++k)
      for (int j=-halo; j<ny+halo; ++j)
        for (int i=-halo; i<nx+halo; ++i) {
          const int pos[] = {i,j,k};
          const int q = i+1+(nx+2)*(j+1+(ny+2)*(k+1));
          visit(pos,cell(i,j,k),q);
        }
  }
};

// COAST compressible IEM stage. The caller owns the step-start history,
// geometry, stochastic forcing and controls. The field-major scalar array
// starts with one auxiliary field, followed by the physical fields.
// Pass trial storage. Discard it on failure. The caller validates lengths,
// non-aliasing and collective agreement on the layout and controls before
// entry. Domain exchanges operate on compact, x-fast, single-halo buffers.
template<class Boundary, class Comm, class Trace = PdfTrace>
bool advance_pdf(SolverMode mode, const PdfGrid& grid, const PdfTime& time,
                 int fields, int species, std::vector<PdfScalar>& scalars,
                 Boundary patch, Comm& comm, Trace trace = {}) {
  if (mode != SolverMode::coast || fields < 2 || species < 1 ||
      (std::size_t(fields)+1)*(std::size_t(species)+1) != scalars.size() ||
      !(time.dt > 0) || !std::isfinite(time.dt) || !time.mixing.supported()) return false;
  const auto& n = grid.size;
  const auto limit = std::numeric_limits<int>::max();
  if (n[0] < 1 || n[1] < 1 || n[2] < 1 || scalars.size() > std::size_t(limit) ||
      std::size_t(n[0])+4 > std::size_t(limit)/(std::size_t(n[1])+4)/(std::size_t(n[2])+4))
    return false;
  const PdfLayout box{n[0],n[1],n[2]};
  const int components = species+1;
  std::vector<float> gamma(box.cells()), x(box.compact());
  std::array<std::vector<float>,3> face;
  for (auto& a : face) a.resize(box.cells());
  std::vector<PdfRow> rows(box.compact());
  std::vector<float> rates(box.nx);
  auto exchange = [&](float* a) {
    box.each(1,[&](const int*,int p,int q) { x[q] = a[p]; });
    comm.exchange(x.data());
    box.each(1,[&](const int*,int p,int q) { a[p] = x[q]; });
  };

  auto sweep = [&](int base) {
    for (int p=0; p<box.cells(); ++p)
      gamma[p] = grid.turbulent[p]/.70f+grid.molecular[p]/.70f;
    exchange(gamma.data());
    for (int d=0; d<3; ++d) {
      const int s = grid.stride(d);
      const auto& a = grid.axis[d];
      auto& g = face[d];
      std::fill(g.begin(),g.end(),0.f);
      box.each(0,[&](const int* pos,int p,int) {
        const auto build = [&](int i,int j) {
          const bool low = j == -1 && pdf_patch(patch,2*d,pos,base).marker != -100;
          const bool high = j == n[d]-1 && pdf_patch(patch,2*d+1,pos,base).marker != -100;
          const PdfFace f{a.weight[i],a.flux[i+s],a.metric[d][i],grid.volume[i],
                          low ? 0.f : grid.distance(i-s,s),grid.distance(i,s),
                          high ? 0.f : grid.distance(i+s,s),gamma[i],gamma[i+s],
                          grid.open(i),grid.open(i+s),grid.open(i+2*s)};
          g[i] = kTvd.face(f,components,time.small,time.epsilon,[&](int c,int offset) {
            return scalars[base+c].value[i+offset*s];
          });
        };
        if (pos[d] == 0) build(p-s,-1);
        build(p,pos[d]);
      });
      exchange(g.data());
      box.each(0,[&](const int* pos,int p,int) {
        if (pos[d] == 0) trace.face(d,p-s,g[p-s]);
        trace.face(d,p,g[p]);
      });
    }
    // Physical ghost diffusivity is cleared only after the three TVD passes.
    box.each(0,[&](const int* pos,int p,int) {
      for (int d=0; d<3; ++d) {
        if (pos[d] == 0 && pdf_patch(patch,2*d,pos,base).marker != -100)
          gamma[p-grid.stride(d)] = 0.f;
        if (pos[d] == n[d]-1 && pdf_patch(patch,2*d+1,pos,base).marker != -100)
          gamma[p+grid.stride(d)] = 0.f;
      }
    });
  };

  return advance_pdf(fields,species,[&](PdfEquation e) {
    const int base = int(e.field)*components;
    const int slot = base+int(e.component);
    const auto& scalar = scalars[slot];
    trace.begin(e);
    if (e.component == 0) sweep(base);
    const float* target = e.field ? scalars[e.component].value : nullptr;
    box.each(1,[&](const int*,int p,int q) { x[q] = scalar.value[p]; });
    int index = 0;
    box.each(0,[&](const int* pos,int p,int q) {
      const PdfRow spatial = pdf_spatial(grid,gamma.data(),
          {face[0].data(),face[1].data(),face[2].data()},scalar.value,p);
      auto a = spatial;
      if (e.field) a.rhs += scalar.noise[p];
      if (e.heat) a.rhs = grid.work(p,a.rhs);
      std::array<PdfBoundary,6> bc{};
      for (int d=0; d<3; ++d) {
        if (pos[d] == 0) bc[2*d] = pdf_patch(patch,2*d,pos,slot);
        if (pos[d] == n[d]-1) bc[2*d+1] = pdf_patch(patch,2*d+1,pos,slot);
        bc[2*d].fluid = grid.open(p-grid.stride(d));
        bc[2*d+1].fluid = grid.open(p+grid.stride(d));
      }
      // Let the solver's first global reduction propagate any unsupported
      // boundary, so no rank leaves its peers in an exchange.
      if (!pdf_boundary(a,grid.open(p),bc))
        a.center = std::numeric_limits<float>::quiet_NaN();
      else if (grid.inlet && grid.inlet[p] && grid.open(p))
        a = {}; // Prescribed surface owner: only time and mixing remain.
      rows[q] = a;
      if (target && pos[0] == 0)
        time.mixing.rates(box.nx,grid.volume+p,grid.molecular+p,grid.turbulent+p,rates.data());
      pdf_time(rows[q],grid,time,p,scalar.history[p],rates[pos[0]],target);
      trace.row(index++,p,x[q],spatial,a,rows[q]);
    });
    const auto result = kBicgstab.solve(rows.data(),x.data(),box.nx,box.ny,box.nz,
        scalar.scale,scalar.tolerance,scalar.limit,time.small,comm,e.field == 0);
    trace.end(result);
    if (!result.valid) return false;
    // Only the owned solution changes. The next sweep sees it, while the
    // old field and its incoming overlaps retain their step-start values.
    index = 0;
    box.each(0,[&](const int*,int p,int q) {
      scalar.value[p] = x[q];
      trace.solution(index++,x[q]);
    });
    return true;
  });
}

}  // namespace hundun::v04::detail
