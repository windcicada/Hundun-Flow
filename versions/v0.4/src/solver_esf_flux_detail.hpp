// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09
#pragma once

#include "solver_mass_source_detail.hpp"
#include "field_view_interval_detail.hpp"
#include "solver_scalar_boundary_detail.hpp"
#include "hundun/v04_ibm.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <cstdlib>
#include <cstring>

namespace hundun::v04::detail {

// One solve only. Never reuse coefficients across calls or in a dense
// terminal residual. The diagonal retains the original long-double order.
struct FluxStencilRow {
  long double diagonal{};
  std::array<double,6> dm{};
  double mass{},pairing{};
  unsigned char incoming{},recheck{};
};

// Call with a nonempty face, component or cell mask.
inline unsigned lowest_flux_bit(std::uint64_t word) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return static_cast<unsigned>(__builtin_ctzll(word));
#else
  unsigned shift=0;while (!(word&1)) { word>>=1; ++shift; }return shift;
#endif
}

// Inflow geometry is common to every component in a cell. Keep the
// original face order for the extended-precision sum. Only the calling
// sweep can certify that all the donors are cells or exchanged ghosts.
struct FluxDonors {
  struct Entry { const double* value; double dm; };
  Entry entries[6];
  unsigned count{};

  void prepare(const FluxStencilRow& row, const double* center,
               std::ptrdiff_t sy, std::ptrdiff_t sz) noexcept {
    const std::ptrdiff_t offsets[]{-1,1,-sy,sy,-sz,sz};
    for (unsigned bits=row.incoming & 63U;bits;bits&=bits-1) {
      const auto f=lowest_flux_bit(bits);
      entries[count++]={center+offsets[f],row.dm[f]};
    }
  }
  long double apply(long double rhs, std::size_t offset) const noexcept {
    // Interior 3D rows commonly have three or four inflow faces. Keep
    // their subtraction order and the same extended intermediates.
    if (count==3 || count==4) {
      for (unsigned j=0;j<3;++j)
        rhs-=static_cast<long double>(entries[j].dm)*entries[j].value[offset];
      if (count==4)
        rhs-=static_cast<long double>(entries[3].dm)*entries[3].value[offset];
    } else {
      for (unsigned j=0;j<count;++j)
        rhs-=static_cast<long double>(entries[j].dm)*entries[j].value[offset];
    }
    return rhs;
  }
};

// Relax local upwind dependencies using the already assembled pressure
// correction. These are only proposals for the next global iteration.
// Physical donors always wait for the full boundary relation. MPI donors
// can use the last exchanged value until the next global iteration.
// A local sweep never tests convergence or certifies a terminal residual.
struct LocalFluxSweep {
  static constexpr unsigned start=3, passes=6;
  static constexpr bool held_mpi=true;
  using Bits = std::uint64_t;
  const FluxStencilRow* rows;
  ConstFieldView seed;
  FieldView state, scratch;
  Span<const std::uint8_t> activity;
  unsigned char *changes, *flags;
  Bits *dirty, *queue;
  bool signed_auxiliary;
  unsigned wait=63U;
  // Optional, padded like flags. Valid only while seed, rows and all
  // received ghosts stay fixed during this invocation of run().
  unsigned char* fixed{};

  static unsigned wait_mask(const BoundaryPlan& boundary) noexcept {
    if (!held_mpi) return 63U;
    unsigned mask=0;
    for (unsigned f=0;f<6;++f) {
      const BoundaryFacePlan* face=nullptr;
      if (!boundary.face(static_cast<CartesianFace>(f),face) || !face ||
          (face->local_owner && !face->periodic)) mask |= 1U<<f;
    }
    return mask;
  }

  static unsigned select(Bits bits, bool descending) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    return descending ? 63U-unsigned(__builtin_clzll(bits)) : unsigned(__builtin_ctzll(bits));
#else
    unsigned bit = descending ? 63U : 0U;
    while (!(bits & (Bits{1} << bit))) bit = descending ? bit-1 : bit+1;
    return bit;
#endif
  }

  static unsigned external(Int3 c, Int3 n) noexcept {
    return unsigned(c.x==0) | (unsigned(c.x+1==n.x)<<1) |
        (unsigned(c.y==0)<<2) | (unsigned(c.y+1==n.y)<<3) |
        (unsigned(c.z==0)<<4) | (unsigned(c.z+1==n.z)<<5);
  }

  // Preserve the frozen row arithmetic, including the ordering and extended
  // precision of the six incoming terms. Propagate even a signed zero change.
  bool update(Int3 c, std::size_t line, unsigned inflow, unsigned mask) const noexcept {
    const Int3 n = seed.interior;
    const auto i = line*n.x+c.x;
    if (activity.size && !activity.data[i]) return true;
    const auto& a = rows[i];
    if (!(a.incoming & inflow) || (a.incoming & external(c,n) & wait)) return true;
    const auto pitch=std::size_t(n.x)+2, slab=pitch*(n.y+2);
    const auto j=(c.z+1)*slab+(c.y+1)*pitch+c.x+1;
    if (fixed) {
      mask &= ~fixed[j];
      if (!mask) return true;
    }
    unsigned reusable=mask;
    FluxDonors donors;
    donors.prepare(a,&state.unchecked(c,0),state.stride_y,state.stride_z);
    unsigned changed{};
    while (mask) {
      const auto s = select(mask,false);
      mask &= mask-1;
      long double rhs = static_cast<long double>(a.mass)*seed.unchecked(c,s);
      rhs=donors.apply(rhs,s*state.component_stride);
      const auto q = double(rhs/a.diagonal);
      if (!std::isfinite(q) || !std::isfinite(double(std::abs(a.diagonal*state.unchecked(c,s))+std::abs(rhs))) ||
          (!signed_auxiliary && s+1<seed.components && (q<0. || q>1.))) return false;
      if (std::memcmp(&q,&state.unchecked(c,s),sizeof q)) {
        changed |= 1U<<s;
        // On a repeat the old value in the scale check would be q.
        // If it would overflow, leave that later check to the caller.
        if (fixed && !std::isfinite(double(std::abs(a.diagonal*q)+std::abs(rhs))))
          reusable &= ~(1U<<s);
        state.unchecked(c,s)=scratch.unchecked(c,s)=q;
      }
    }
    // The same input bits now reproduce the stored q and pass all checks.
    if (fixed) fixed[j] |= static_cast<unsigned char>(reusable);
    if (changed) {
      if (fixed) {
        // Invalidate at the write, before any other donor can trigger
        // that row. The padding absorbs stores across partition faces.
        const auto keep=static_cast<unsigned char>(~changed);
        if (a.dm[0]>0.) fixed[j-1] &= keep;
        if (a.dm[1]>0.) fixed[j+1] &= keep;
        if (a.dm[2]>0.) fixed[j-pitch] &= keep;
        if (a.dm[3]>0.) fixed[j+pitch] &= keep;
        if (a.dm[4]>0.) fixed[j-slab] &= keep;
        if (a.dm[5]>0.) fixed[j+slab] &= keep;
      }
      // queue/changes are consumed locally. dirty/flags keep the union for
      // the next Jacobi sweep, even if a later update cancels this change.
      flags[j] |= static_cast<unsigned char>(changed);
      changes[i] |= static_cast<unsigned char>(changed);
      dirty[line] |= Bits{1}<<c.x;
      queue[line] |= Bits{1}<<c.x;
    }
    return true;
  }

  bool run(unsigned count) const noexcept {
    const auto n = seed.interior;
    const std::size_t lines = std::size_t(n.y)*n.z;
    if (fixed) std::memset(fixed,0,(std::size_t(n.x)+2)*(n.y+2)*(n.z+2));
    std::copy_n(dirty,lines,queue);
    // Visit each cell at most once per pass. Reversed dependencies and
    // cycles may leave pending bits; the regular sweep owns those too.
    for (unsigned pass=0; pass<count; ++pass) {
      const bool descending = pass%2;
      for (std::size_t l=0; l<lines; ++l) {
        const auto row = descending ? lines-1-l : l;
        if (!queue[row]) continue;
        const int z = int(row/n.y), y = int(row%n.y);
        Bits left=~Bits{};
        while (const Bits pending = queue[row]&left) {
          const int x = int(select(pending,descending));
          const Bits bit = Bits{1}<<x;
          left = descending ? bit-1 : ~(bit | (bit-1));
          queue[row] ^= bit;
          const auto i = row*n.x+x;
          const unsigned mask = changes[i];
          changes[i]=0;
          if (!mask || (activity.size && !activity.data[i])) continue;
          const auto& dm = rows[i].dm;
          if ((x && dm[0]>0. && !update({x-1,y,z},row,2,mask)) ||
              (x+1<n.x && dm[1]>0. && !update({x+1,y,z},row,1,mask)) ||
              (y && dm[2]>0. && !update({x,y-1,z},row-1,8,mask)) ||
              (y+1<n.y && dm[3]>0. && !update({x,y+1,z},row+1,4,mask)) ||
              (z && dm[4]>0. && !update({x,y,z-1},row-n.y,32,mask)) ||
              (z+1<n.z && dm[5]>0. && !update({x,y,z+1},row+n.y,16,mask)))
            return false;
        }
      }
    }
    return true;
  }
};

struct StatisticalFluxReport {
  unsigned iterations{};
  double residual{};
  double convergence_residual{};
  double mass_pairing_residual{};
  double composition_closure{};
  // Rank-local failure evidence, retained across the consensus boundary.
  unsigned failure_reason{}; // 1 carrier mass, 2 solid face, 3 tuple, 4 closure, 5 inlet authority
  Int3 failure_cell{};
  std::array<double,3> failure_values{};
  double predictor_update{}; // max(|delta Y|, |delta h| / (1 MJ/kg))
};

// A complete [Y_1,...,Y_N,h] tuple uses one pressure-flux correction matrix:
//   M q + sum_faces dm q_upwind = M_star q_star,
//   M_star = M_n - dt div(F_star), M = M_n - dt div(F),
//   dm = dt (F - F_star).
// q_star is the immutable post-transport/post-chemistry state. M here is the
// continuity mass, distinct from the provisional pressure EOS density. Their
// agreement remains a final coupled-flow acceptance condition. This map
// commutes with ensemble averaging and h -> h + sum_s c_s Y_s, including a
// signed auxiliary tuple. It contributes a flux, never a chemical source.
//
// The caller owns the candidate/scratch and the attempt transaction. A failed
// call leaves that candidate uncommitted; seed, accepted density and both
// fluxes are read-only. close_ghosts closes scalar AND enthalpy boundaries for
// this realization, after its MPI/periodic halo. Physical ghosts represent
// face values through the same mirror convention as the public equations.
template<class CloseGhosts>
Status correct_statistical_flux(const CartesianKernelPlan& kernels,
    ConstFieldView accepted_density, ConstFieldView seed,
    ConstFaceFluxView frozen_flux, ConstFaceFluxView final_flux, double dt,
    Span<const std::uint8_t> activity, bool signed_auxiliary,
    const BoundaryPlan& boundary, ConstFieldView velocity,
    FieldView iterate, FieldView next, HaloEngine& halo, StageId stage,
    ReductionEngine& reductions, CloseGhosts&& close_ghosts,
    StatisticalFluxReport& report, ConstFieldView candidate={},
    bool audit_only=false, const IbmEquationInterfacePlan* immersed=nullptr,
    HaloEngine* adjacent_halo=nullptr, Span<std::uint64_t> line_storage={},
    Span<FluxStencilRow> coefficients={}, bool local_sweeps=false,
    bool intermediate=false) noexcept {
  constexpr std::uint32_t invalid = 10231U, unconverged = 10232U;
  constexpr double tolerance = 32 * std::numeric_limits<double>::epsilon();
  // A provisional flow iterate may use a bounded absolute update in
  // physical units. Endpoint remaps and audits always use the original
  // componentwise relative test, even for a trace species near zero.
  const bool predict = intermediate && local_sweeps && !audit_only && !signed_auxiliary;
  constexpr double update_limit = 1.e-12;
  report = {};
  const auto cells = seed.interior;
  const auto nc = seed.components;
  const std::size_t count = std::size_t(cells.x) * cells.y * cells.z;
  const double a0 = 1 / dt;
  Status local;
  if (kernels.fingerprint()==0 || kernels.cells().x!=cells.x ||
      kernels.cells().y!=cells.y || kernels.cells().z!=cells.z ||
      !valid_cells(cells) || nc < 3 || !std::isfinite(dt) || !(dt > 0) ||
      !std::isfinite(a0) ||
      !valid_cell_view(seed, cells, 0, nc, 0) ||
      !valid_cell_view(accepted_density, cells, 0, 1, 0) ||
      !valid_cell_view(velocity, cells, 0, 3, 0) ||
      !valid_cell_view(as_const(iterate), cells, 0, nc, 1) ||
      !valid_cell_view(as_const(next), cells, 0, nc, 0) ||
      field_views_overlap(seed,iterate) || field_views_overlap(seed,next) ||
      field_views_overlap(iterate,next) ||
      field_views_overlap(accepted_density,iterate) || field_views_overlap(accepted_density,next) ||
      field_views_overlap(velocity,iterate) || field_views_overlap(velocity,next) ||
      (candidate.base && (!valid_cell_view(candidate,cells,0,nc,0) ||
          field_views_overlap(candidate,iterate) || field_views_overlap(candidate,next))) ||
      (audit_only && !candidate.base) ||
      !valid_flux_view(frozen_flux, cells, frozen_flux.revision) ||
      !valid_flux_view(final_flux, cells, final_flux.revision) ||
      (activity.size && (activity.size != count || !activity.data)))
    local = {StatusCode::invalid_plan, invalid};
  const auto immersed_activity=immersed ? immersed->cell_activity() : Span<const std::uint8_t>{};
  if(local && immersed) {
    if(immersed_activity.size!=count || !immersed_activity.data || activity.size!=count)
      local={StatusCode::invalid_plan,invalid};
    if(local)local=immersed->validate_interface_flux(frozen_flux);
    if(local)local=immersed->validate_interface_flux(final_flux);
    if(!local)report.failure_reason=5;
  }
  const auto active = [&](std::size_t i) { return !activity.size || activity.data[i]; };
  const std::array<ConstFaceFieldView,3> base{frozen_flux.x,frozen_flux.y,frozen_flux.z};
  const std::array<ConstFaceFieldView,3> final{final_flux.x,final_flux.y,final_flux.z};
  // Arena identity is shared by disjoint fields. Actual storage intervals
  // establish aliasing, including immutable face and density inputs.
  for (auto flux : {frozen_flux, final_flux})
    for (auto face : {flux.x,flux.y,flux.z})
      if (cell_face_views_overlap(iterate,face) || cell_face_views_overlap(next,face))
        local={StatusCode::invalid_plan,invalid};
  // Build first-sweep rows while both carrier masses and all adjacent
  // fluxes are hot. Only the coefficient scratch is written in preflight.
  // Audits and dense rechecks assemble independently from the face fields.
  const bool preassemble=local_sweeps && !audit_only && coefficients.data &&
      coefficients.size>=count;
  const auto assemble=[&](Int3 c,double ms,double mf,FluxStencilRow& row) {
    long double diagonal=mf, net{};
    unsigned incoming{};
    for(unsigned f=0;f<6;++f) {
      const unsigned a=f/2;
      const int sign=f%2 ? 1 : -1;
      Int3 face=c;
      if(sign>0)++(a==0 ? face.x : a==1 ? face.y : face.z);
      const double delta=sign*(final[a].unchecked(face)-base[a].unchecked(face))/a0;
      row.dm[f]=delta;
      diagonal+=std::max(delta,0.);
      net+=delta;
      if(delta<0)incoming|=1U<<f;
    }
    row.diagonal=diagonal;
    row.mass=ms;
    row.pairing=double(std::abs(mf-ms+net)/(mf+ms));
    row.incoming=static_cast<unsigned char>(incoming);
    row.recheck=0xff;
  };
  // Complete local preflight precedes candidate publication and any halo.
  for (auto flux : {frozen_flux, final_flux})
    for (auto face : {flux.x,flux.y,flux.z})
      for (int z=0;z<face.extents.z && local;++z)
        for (int y=0;y<face.extents.y && local;++y)
          for (int x=0;x<face.extents.x;++x)
            if (!std::isfinite(face.unchecked({x,y,z}))) {
              local={StatusCode::rejected_step,invalid}; break;
            }
  std::size_t i{};
  for (int z=0;z<cells.z && local;++z) for (int y=0;y<cells.y && local;++y)
    for (int x=0;x<cells.x;++x,++i) {
      const Int3 c{x,y,z};
      if(immersed && bool(activity.data[i])!=bool(immersed_activity.data[i])) {
        local={StatusCode::invalid_plan,invalid};break;
      }
      const double mn=accepted_density.unchecked(c,0)*cell_volume(kernels,c);
      const double ms=active(i) ? frozen_density_carrier_mass(frozen_flux,c,mn,a0) : mn;
      const double mf=active(i) ? frozen_density_carrier_mass(final_flux,c,mn,a0) : mn;
      if (!(mn>0) || !(ms>0) || !(mf>0) || !std::isfinite(mn+ms+mf)) {
        report.failure_reason=1;report.failure_cell=c;report.failure_values={mn,ms,mf};
        local={StatusCode::rejected_step,invalid}; break;
      }
      if (preassemble && active(i)) assemble(c,ms,mf,coefficients.data[i]);
      if (!active(i)) {
        for (unsigned f=0;f<6;++f) {
          const unsigned axis=f/2; Int3 face=c;
          if (f%2) ++(axis==0 ? face.x : axis==1 ? face.y : face.z);
          if (base[axis].unchecked(face)!=0 || final[axis].unchecked(face)!=0) {
            double prescribed{};
            // A fixed IBM inlet carries the same already-accounted flux in
            // both histories. Its correction dm is exactly zero; every
            // other solid face retains the impermeable contract.
            if(immersed && immersed->prescribed_face_flux(static_cast<CartesianAxis>(axis),face,prescribed) &&
                base[axis].unchecked(face)==prescribed && final[axis].unchecked(face)==prescribed) continue;
            report.failure_reason=2;report.failure_cell=c;
            report.failure_values={double(f),base[axis].unchecked(face),final[axis].unchecked(face)};
            local={StatusCode::rejected_step,invalid};
          }
        }
      }
      long double sum{};
      for (unsigned s=0;s<nc;++s) {
        const double q=seed.unchecked(c,s);
        if (!std::isfinite(q) || !std::isfinite(ms*q) ||
            (!signed_auxiliary && active(i) && s+1<nc && (q<0 || q>1))) {
          report.failure_reason=3;report.failure_cell=c;report.failure_values={double(s),q,ms*q};
          local={StatusCode::rejected_step,invalid}; break;
        }
        if (s+1<nc) sum+=q;
      }
      if (local && active(i) && std::abs(sum-1)>2e-12L) {
        report.failure_reason=4;report.failure_cell=c;report.failure_values={double(sum),0,0};
        local={StatusCode::rejected_step,invalid};
      }
    }
  // Reuse the mode vote for preflight on provisional solves. No access
  // to candidate storage before all ranks have confirmed valid inputs.
  Status status;
  if (!predict) {
    status=reductions.consensus(local);
    if (!status) return status;
  }
  // Interior Jacobi rows have immutable coefficients and six face neighbours.
  // A bitwise unchanged stencil reproduces the previous update exactly.
  // Partition and physical boundaries always consume fresh ghost values.
  std::unique_ptr<unsigned char[]> changed;
  if (!audit_only && std::getenv("HF_P1_SPARSE"))
    changed.reset(new(std::nothrow) unsigned char[count]);
  // Vote in the existing sparse-mode reduction. A missing adjacent
  // plan forces the wide route. Any opt-out retains ordinary control.
  const char* option=std::getenv("HF_P5_EXCHANGE");
  const bool requested=option && std::strcmp(option,"1")==0;
  const double modes[]{changed ? 1.0 : 0.0,
      !adjacent_halo || adjacent_halo==&halo ? 2.0 : (requested ? 0.0 : 1.0)};
  double agreed[2]{};
  status=reductions.checked_max({modes,2},{agreed,2},local);
  if(!status)return status;
  const auto initial=candidate.base ? candidate : seed;
  for (unsigned s=0;s<nc;++s) for (int z=0;z<cells.z;++z)
    for (int y=0;y<cells.y;++y)
      std::memcpy(&iterate.unchecked({0,y,z},s),&initial.unchecked({0,y,z},s),
                  cells.x*sizeof(double));
  const double global_sparse=agreed[0];
  const bool allow_narrow=global_sparse!=0 && agreed[1]<2;
  const bool checked_exchange=allow_narrow && agreed[1]==0;
  struct NarrowEpoch {
    HaloEngine* plan{};
    ~NarrowEpoch() {
      // The wide terminal check alone certifies the accepted ghosts.
      if(plan)plan->close_prepared_epoch(false,plan->lowest_failing_rank());
    }
  } epoch;
  const std::size_t plane=std::size_t(cells.x)*cells.y;
  // Track eight independent scalar stencils in one byte. For larger
  // mechanisms or scratch views without a face layer, keep the row path.
  const bool components=changed && nc<=8 && std::getenv("HF_P2_COMPONENTS") &&
      valid_cell_view(as_const(next),cells,0,nc,1);
  const std::size_t pitch=std::size_t(cells.x)+2, slab=pitch*(cells.y+2);
  std::unique_ptr<unsigned char[]> flags;
  if(components)flags.reset(new(std::nothrow) unsigned char[slab*(cells.z+2)]{});
  // In component mode the old per-cell byte is available as the next
  // dirty mask. Never overwrite a neighbour mask within a Jacobi sweep.
  const bool staged=flags && std::getenv("HF_P3_REMAP");
  const auto index=[&](Int3 c) {
    return (c.z+1)*slab+(c.y+1)*pitch+c.x+1;
  };
  const auto differs=[](double a,double b) {
    return std::memcmp(&a,&b,sizeof a)!=0;
  };
  // One word per local x-line. Keep the previous change set immutable
  // while expanding it by one Jacobi stencil. A zero bit is safe only
  // after including changes received or imposed at all six faces.
  using Bits=std::uint64_t;
  const std::size_t lines=std::size_t(cells.y)*cells.z;
  // First sweep is always dense; every previous word is overwritten
  // on commit and pending_lines is regenerated before any sparse read.
  auto* const previous=staged && cells.x<=64 && line_storage.size>=2*lines
      ? line_storage.data : nullptr;
  auto* const pending_lines=previous ? previous+lines : nullptr;
  auto* const frozen=previous && !audit_only && coefficients.size>=count
      ? coefficients.data : nullptr;
  // Never fall back to a different update order on allocation failure.
  // The next halo consensus conveys this failure to every participant.
  if(local_sweeps && !audit_only && !frozen)
    local={StatusCode::invalid_plan,invalid};
  const unsigned wait = local_sweeps ? LocalFluxSweep::wait_mask(boundary) : 63U;
  const Bits valid_x=cells.x>=64 ? ~Bits{} : (Bits{1}<<cells.x)-1;
  const auto refresh=[&](HaloEngine& plan) {
    Status result;
    if(checked_exchange && &plan==adjacent_halo) {
      result=plan.exchange_prepared_checked(stage,{&iterate,1});
    } else {
      HaloTicket ticket;
      result=plan.begin(stage,{&iterate,1},{},ticket);
      if(result)result=plan.finish(ticket,{&iterate,1});
    }
    if(result)result=close_ghosts(iterate);
    // Certify entry together with the first wide boundary closure.
    if(result && checked_exchange && !epoch.plan) {
      result=adjacent_halo->enter_prepared_epoch();
      if(result)epoch.plan=adjacent_halo;
    }
    return reductions.consensus(result ? local : result);
  };
  for (unsigned iteration=0;iteration<128;++iteration) {
    ++iterate.revision;
    const bool narrow=allow_narrow && iteration!=0;
    status=refresh(narrow ? *adjacent_halo : halo);
    if (!status) return status;
    if(previous && iteration) {
      for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y) {
        const auto k=std::size_t(z)*cells.y+y;
        const Bits center=previous[k];
        Bits near=center | (center>>1) | (center<<1);
        if(y)near|=previous[k-1];
        if(y+1<cells.y)near|=previous[k+1];
        if(z)near|=previous[k-cells.y];
        if(z+1<cells.z)near|=previous[k+cells.y];
        pending_lines[k]=near&valid_x;
      }
    }
    // Compare actual received and closed face values. Store the previous
    // trace in the otherwise unused scratch ghosts, never in accepted data.
    if(flags) {
      // The y and z traces have contiguous x segments. In a sparse
      // tail most complete segments compare equal. Neither round nor
      // compare as floating-point values; signed zero also matters.
      if(previous) {
        for(int a=1;a<3;++a)for(int side=0;side<2;++side) {
          const int depth=a==1 ? cells.y : cells.z;
          const int width=a==1 ? cells.z : cells.y;
          const int g=side ? depth : -1;
          const int b=side ? depth-1 : 0;
          for(int u=0;u<width;++u) {
            const Int3 first=a==1 ? Int3{0,g,u} : Int3{0,u,g};
            const auto row=a==1 ? std::size_t(u)*cells.y+b : std::size_t(b)*cells.y+u;
            auto* mask=flags.get()+index(first);
            std::memset(mask,0,std::size_t(cells.x));
            for(unsigned s=0;s<nc;++s) {
              const auto* now=&iterate.unchecked(first,s);
              auto* last=&next.unchecked(first,s);
              const auto bytes=std::size_t(cells.x)*sizeof(double);
              if(!iteration) {
                std::memcpy(last,now,bytes);
                continue;
              }
              if(std::memcmp(last,now,bytes)==0)continue;
              Bits touched{};
              for(int x=0;x<cells.x;++x)if(differs(now[x],last[x])) {
                mask[x]|=1U<<s;
                touched|=Bits{1}<<x;
                last[x]=now[x];
              }
              pending_lines[row]|=touched;
            }
          }
        }
      }
      for(int a=0;a<(previous ? 1 : 3);++a) {
        const int n[]{cells.x,cells.y,cells.z};
        for(int side=0;side<2;++side)
          for(int v=0;v<n[(a+2)%3];++v)
            for(int u=0;u<n[(a+1)%3];++u) {
              int pos[3]{};
              pos[a]=side ? n[a] : -1; pos[(a+1)%3]=u; pos[(a+2)%3]=v;
              const Int3 g{pos[0],pos[1],pos[2]};
              unsigned mask=0;
              for(unsigned s=0;s<nc;++s) {
                auto& last=next.unchecked(g,s);
                const double now=iterate.unchecked(g,s);
                if(!iteration || differs(now,last))mask|=1U<<s;
                last=now;
              }
              flags[index(g)]=static_cast<unsigned char>(mask);
              if(mask && previous && iteration) {
                pos[a]=side ? n[a]-1 : 0;
                pending_lines[std::size_t(pos[2])*cells.y+pos[1]] |= Bits{1}<<pos[0];
              }
            }
      }
    }
    // Repeat the complete residual evaluation on the same halo before
    // accepting. A skipped row never supplies a terminal residual.
    const auto current_view=as_const(iterate);
    bool sparse=iteration!=0 && global_sparse!=0;
    for (;;) {
    double maximum[5]{};
    i=0;
    for (int z=0;z<cells.z && local;++z) for (int y=0;y<cells.y && local;++y)
    {
      const auto row=std::size_t(z)*cells.y+y;
      const bool selective=sparse && previous;
      Bits todo=selective ? pending_lines[row] : 0;
      for (int x=0;selective ? todo!=0 : x<cells.x;++x) {
        if (selective) { x=int(lowest_flux_bit(todo)); todo&=todo-1; }
        i=row*cells.x+x;
        const Int3 c{x,y,z};
        if(staged)changed[i]=0;
        unsigned pending=~0U;
        if(sparse && flags) {
          const auto j=index(c);
          pending=flags[j] | flags[j-1] | flags[j+1] | flags[j-pitch] |
              flags[j+pitch] | flags[j-slab] | flags[j+slab];
          if(!pending)continue;
          if(frozen && active(i)) {
            // The owner remains a dependency, including at physical
            // boundaries. A changed downstream value cannot affect the
            // upwind RHS. Discard it only for a certified fixed point.
            const auto in=frozen[i].incoming;
            unsigned needed=flags[j] | frozen[i].recheck;
            if(in&1) needed|=flags[j-1];
            if(in&2) needed|=flags[j+1];
            if(in&4) needed|=flags[j-pitch];
            if(in&8) needed|=flags[j+pitch];
            if(in&16)needed|=flags[j-slab];
            if(in&32)needed|=flags[j+slab];
            pending&=needed;
            if(!pending)continue;
          }
        } else if (sparse && changed && x && y && z && x+1<cells.x && y+1<cells.y && z+1<cells.z &&
            !(changed[i] | changed[i-1] | changed[i+1] |
              changed[i-cells.x] | changed[i+cells.x] |
              changed[i-plane] | changed[i+plane])) continue;
        if (!active(i)) {
          for (unsigned s=0;s<nc;++s) {
            const double v=seed.unchecked(c,s);
            next.unchecked(c,s)=v;
            if(staged && differs(v,iterate.unchecked(c,s)))changed[i]|=1U<<s;
          }
          continue;
        }
        FluxStencilRow temporary;
        auto& coefficients_row=frozen ? frozen[i] : temporary;
        const bool prepared=iteration==0 && preassemble;
        if(!frozen || (!sparse && !prepared)) {
          const double mn=accepted_density.unchecked(c,0)*cell_volume(kernels,c);
          const double ms=frozen_density_carrier_mass(frozen_flux,c,mn,a0);
          const double mf=frozen_density_carrier_mass(final_flux,c,mn,a0);
          assemble(c,ms,mf,coefficients_row);
        }
        const auto& dm=coefficients_row.dm;
        const double ms=coefficients_row.mass;
        const long double diagonal=coefficients_row.diagonal;
        maximum[2]=std::max(maximum[2],coefficients_row.pairing);
        const auto physical=coefficients_row.incoming & LocalFluxSweep::external(c,cells) & wait;
        FluxDonors donors;
        if (!physical)
          donors.prepare(coefficients_row,&iterate.unchecked(c,0),iterate.stride_y,iterate.stride_z);
        long double sum{};
        // Unchanged components retain their previous update in next.
        const bool masked=sparse && flags;
        for (unsigned s=0;masked ? pending!=0 : s<nc;++s) {
          if (masked) { s=lowest_flux_bit(pending); pending&=pending-1; }
          long double rhs=static_cast<long double>(ms)*seed.unchecked(c,s);
          if (!physical) {
            rhs=donors.apply(rhs,s*iterate.component_stride);
          } else {
            // Preserve the physical ghost relation, including conditional
            // outlet backflow. All other faces use actual cell values.
            auto scalar=current_view;
            scalar.base+=s*scalar.component_stride; scalar.components=1;
            const Int3 neighbours[]={{x-1,y,z},{x+1,y,z},{x,y-1,z},{x,y+1,z},{x,y,z-1},{x,y,z+1}};
            for (unsigned f=0;f<6;++f) if (dm[f]<0) {
              const auto d=neighbours[f];
              const double donor=(physical & (1U<<f))
                  ? scalar_upwind_donor(boundary,scalar,d,velocity) : scalar.unchecked(d,0);
              rhs-=static_cast<long double>(dm[f])*donor;
            }
          }
          const long double lhs=diagonal*iterate.unchecked(c,s);
          const long double residual=std::abs(lhs-rhs), scale=std::abs(lhs)+std::abs(rhs);
          const long double quantization=.5L*diagonal*std::numeric_limits<double>::denorm_min();
          const double q=double(rhs/diagonal);
          if (!std::isfinite(q) || !std::isfinite(double(scale)) ||
              (!signed_auxiliary && s+1<nc && (q<0 || q>1))) {
            local={StatusCode::rejected_step,invalid}; break;
          }
          next.unchecked(c,s)=q;
          const bool modified=differs(q,iterate.unchecked(c,s));
          if(staged && modified)changed[i]|=1U<<s;
          // This certificate lives only until the next update of this
          // component. No owner or inflow change means identical operands.
          // A half-tolerance bound leaves ample margin for rounding; use
          // the original path unconditionally for borderline values.
          if(frozen) {
            const unsigned bit=1U<<s;
            if(!modified && residual<=.5L*tolerance*scale)
              coefficients_row.recheck&=~bit;
            else coefficients_row.recheck|=bit;
          }
          // Once this sweep must continue, further ratios are immaterial.
          // Every accepted state is still checked with the full operator.
          if (predict) {
            const double delta = std::abs(q - iterate.unchecked(c,s));
            maximum[4] = std::max(maximum[4], s+1==nc ? delta * 1.e-6 : delta);
          }
          if(sparse && flags && maximum[1]>tolerance)continue;
          const auto adjusted=std::max(0.L,residual-quantization);
          const double ratio=scale==0 ? 0. : double(residual/scale);
          maximum[0]=std::max(maximum[0],ratio);
          maximum[1]=std::max(maximum[1],adjusted==residual || scale==0
              ? ratio : double(adjusted/scale));
          if (s+1<nc) sum+=iterate.unchecked(c,s);
        }
        if(!sparse || !flags)maximum[3]=std::max(maximum[3],double(std::abs(sum-1)));
      }
    }
    double global[5]{};
    const std::size_t width = predict ? 5U : 4U;
    status=reductions.checked_max({maximum,width},{global,width},local);
    if (!status) return status;
    report={iteration,global[0],global[1],global[2],global[3]};
    if (audit_only) return {};
    report.predictor_update = global[4];
    // A sparse indication still goes through the wide halo and a dense
    // sweep. The same composition closure and paired mass limits apply.
    const bool small_update = predict && global[4] <= update_limit &&
        (sparse || report.composition_closure <= 2.e-12);
    if (report.convergence_residual<=tolerance || small_update) {
      if (sparse) {
        // Check every row again after restoring the full halo. Confirm
        // that the traces consumed by the sparse sweep have not moved.
        if(narrow) {
          status=refresh(halo);
          if(!status)return status;
          if(flags) {
            const int n[]{cells.x,cells.y,cells.z};
            for(int a=0;a<3;++a)for(int side=0;side<2;++side)
              for(int v=0;v<n[(a+2)%3];++v)for(int u=0;u<n[(a+1)%3];++u) {
                int pos[3]{};
                pos[a]=side ? n[a] : -1;
                pos[(a+1)%3]=u; pos[(a+2)%3]=v;
                const Int3 g{pos[0],pos[1],pos[2]};
                for(unsigned s=0;s<nc;++s)
                  if(differs(iterate.unchecked(g,s),next.unchecked(g,s)))
                    local={StatusCode::numerical_failure,17857};
              }
          }
          status=reductions.consensus(local);
          if(!status)return status;
        }
        sparse=false;
        continue;
      }
      if (report.composition_closure>2e-12 || report.mass_pairing_residual>tolerance)
        return {StatusCode::rejected_step,invalid};
      return {};
    }
    if(previous) {
      for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y) {
        const auto row=std::size_t(z)*cells.y+y;
        Bits todo=sparse ? pending_lines[row] : valid_x;
        Bits dirty_line{};
        // A dense sweep wrote every interior component, including solid
        // rows. Copy complete contiguous x-lines without touching halos.
        if (!sparse) {
          const auto* masks=changed.get()+row*cells.x;
          std::memcpy(flags.get()+index({0,y,z}),masks,cells.x);
          for (int x=0;x<cells.x;++x)
            dirty_line|=Bits(masks[x]!=0)<<x;
          if (dirty_line) for (unsigned s=0;s<nc;++s)
            std::memcpy(&iterate.unchecked({0,y,z},s),&next.unchecked({0,y,z},s),
                        cells.x*sizeof(double));
          previous[row]=dirty_line;
          continue;
        }
        while(todo) {
          const int x=int(lowest_flux_bit(todo));
          todo&=todo-1;
          const auto k=row*cells.x+x;
          const Int3 c{x,y,z};
          unsigned mask=changed[k];
          // All previous dirty cells are in todo. Untouched cells have
          // zero flags already, including on the first empty line.
          flags[index(c)]=changed[k];
          if(mask)dirty_line|=Bits{1}<<x;
          while(mask) {
            const auto component=lowest_flux_bit(mask);
            iterate.unchecked(c,component)=next.unchecked(c,component);
            mask&=mask-1;
          }
        }
        previous[row]=dirty_line;
      }
      if(local_sweeps && iteration>=LocalFluxSweep::start && iteration+1<128) {
        // Only the first, heavily populated batch justifies clearing a
        // full mask. Allocation failure simply evaluates every request.
        std::unique_ptr<unsigned char[]> fixed;
        if (iteration==LocalFluxSweep::start)
          fixed.reset(new(std::nothrow) unsigned char[slab*(cells.z+2)]);
        const LocalFluxSweep sweep{frozen,seed,iterate,next,activity,changed.get(),flags.get(),
                                   previous,pending_lines,signed_auxiliary,wait,fixed.get()};
        if(!sweep.run(LocalFluxSweep::passes))
          local={StatusCode::rejected_step,invalid};
      }
    } else if(staged) {
      std::size_t k{};
      for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)
        for(int x=0;x<cells.x;++x,++k) {
          const Int3 c{x,y,z};
          unsigned dirty=changed[k];
          flags[index(c)]=changed[k];
          while(dirty) {
            unsigned s=0; for(unsigned bit=dirty;!(bit&1U);bit>>=1U)++s;
            iterate.unchecked(c,s)=next.unchecked(c,s);
            dirty&=dirty-1;
          }
        }
    } else for (int z=0;z<cells.z;++z) for (int y=0;y<cells.y;++y)
      for (int x=0;x<cells.x;++x) {
        unsigned dirty=0;
        for (unsigned s=0;s<nc;++s) {
          auto& q=iterate.unchecked({x,y,z},s);
          const double update=next.unchecked({x,y,z},s);
          if(changed && differs(q,update))dirty|=flags ? (1U<<s) : 1U;
          q=update;
        }
        if(flags)flags[index({x,y,z})]=static_cast<unsigned char>(dirty);
        else if(changed)changed[(std::size_t(z)*cells.y+y)*cells.x+x]=static_cast<unsigned char>(dirty);
      }
    break;
    }
  }
  return {StatusCode::rejected_step,unconverged};
}

} // namespace hundun::v04::detail
