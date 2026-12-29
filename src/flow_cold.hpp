// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09
#pragma once
#include <cstdlib>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "flow.hpp"
#include "ibm.hpp"
#include "linear.hpp"
#include "mpi_runtime.hpp"
#include "discrete_cartesian_detail.hpp"
#include "flow_mass_source_detail.hpp"

namespace hundun::detail {
inline bool cold_flow_reuse() noexcept {
  const char* v=std::getenv("HF_P5_FLOW");
  return v && v[0]=='1' && !v[1];
}


// REFERENCE cold-flow row operators, adapted to Hundun field views and linear
// interfaces. Momentum and ordinary h use CN; mass and PDF scalars use BE.
// Spatial and temporal identities are verified separately against the REFERENCE
// condif, gvctr, cmod and step routines. IBM solids receive isolated unit rows.

// REFERENCE gvctr/gvctr3 interpolate the coefficient and midpoint velocity
// separately, then multiply. Interpolating their cellwise product differs
// across a density/composition interface.
inline double cold_coefficient_face_flux(
    double lower_coefficient, double upper_coefficient, double lower_weight,
    const std::array<double, 3>& lower_midpoint_velocity,
    const std::array<double, 3>& upper_midpoint_velocity,
    const std::array<double, 3>& oriented_area, bool blocked) noexcept {
  if (blocked) return 0;
  const double coefficient =
      lower_weight * lower_coefficient + (1 - lower_weight) * upper_coefficient;
  double flux = 0;
  for (unsigned i = 0; i < 3; ++i)
    flux += coefficient *
            (lower_weight * lower_midpoint_velocity[i] +
             (1 - lower_weight) * upper_midpoint_velocity[i]) *
            oriented_area[i];
  return flux;
}

// Return metric*gamma for compress. Gradients are (p_i-p_{i-1})/distance,
// (p_{i+1}-p_i)/distance and (p_{i+2}-p_{i+1})/distance. Preserve vls's
// positive-flow IBM fallback to the upper gradient. Thresholds are explicit:
// REFERENCE uses small=1e-30 and epsilon of its REAL kind for uround.
inline double cold_pressure_limiter_diffusion(
    double lower_gradient, double face_gradient, double upper_gradient,
    double lower_weight, double density_flux, bool lower_stencil_allowed,
    double small, double roundoff) noexcept {
  const bool use_lower = density_flux > 0 && lower_stencil_allowed;
  const double upstream = use_lower ? lower_gradient : upper_gradient;
  const double epsilon = std::max(
      small, roundoff * std::max(std::abs(upstream), std::abs(face_gradient)));
  double ratio =
      upstream / (face_gradient + std::copysign(epsilon, face_gradient));
  if (!std::isfinite(ratio)) ratio = 0;
  const double limiter = 1 - std::max(std::min(2 * ratio, 1.0), 0.0);
  return (use_lower ? 1 - lower_weight : lower_weight) *
         std::abs(density_flux) * limiter;
}

// Prototype for the REFERENCE cold pressure correction, in positive-neighbour
// storage: A*x = diagonal*x - sum(neighbour*x_neighbour).
// Faces use x-,x+,y-,y+,z-,z+ and positive Cartesian flux orientation.
struct ColdPressureFace {
  double projection{};          // metric * interpolated dt
  double owner_lower_weight{};  // REFERENCE w at the lower-index cell
  double density_flux{};        // interpolated drho/dp * U_mid dot area
  double limiter_diffusion{};   // metric * pressure TVD gamma
  double mass_flux{};
  bool solid_neighbour{};
  bool prescribed_mass_flux{};  // fixed IBM inlet flux remains in the RHS
};

struct ColdPressureRow {
  std::array<double, 6> neighbour{};
  double diagonal{};
  double rhs{};
};

// Sum squares relative to a running maximum. A second reduction can then
// combine ranks at the common global maximum without squaring dimensional
// residuals or dividing by zero on ranks with no contributing rows.
struct PressureResidualSquares {
  double scale{}, squares{};
  std::uint64_t count{};
  bool valid{true};

  void add(double residual) noexcept {
    ++count;
    const double magnitude = std::abs(residual);
    if (!std::isfinite(magnitude)) {
      valid = false;
    } else if (magnitude > scale) {
      const double ratio = scale / magnitude;
      squares = 1. + squares * ratio * ratio;
      scale = magnitude;
    } else if (magnitude > 0.) {
      const double ratio = magnitude / scale;
      squares += ratio * ratio;
    }
  }

  double relative_to(double global_maximum) const noexcept {
    if (scale == 0.) return 0.;
    const double ratio = scale / global_maximum;
    return squares * ratio * ratio;
  }
};

// Full row residual evaluated together with its RHS, after halo exchange.
inline double cold_row_residual(const ColdPressureRow& row, double value,
    const std::array<double,6>& neighbours) noexcept {
  double sum=-row.rhs, correction=0;
  const auto add_product=[&](double coefficient,double operand) {
    const double product=coefficient*operand;
    correction+=std::fma(coefficient,operand,-product);
    const double next=sum+product;
    correction+=std::abs(sum)>=std::abs(product)
        ? (sum-next)+product : (product-next)+sum;
    sum=next;
  };
  add_product(row.diagonal,value);
  for(unsigned f=0;f<6;++f)
    if(row.neighbour[f]!=0) add_product(-row.neighbour[f],neighbours[f]);
  return sum+correction;
}

// The global L2 linear criterion and the local continuity criterion use
// different scales. Retain the configured L2 gate and additionally require
// the pressure row to satisfy the density/time scale of each fluid cell.
// Half the final 64-epsilon budget leaves room for the represented rho/flux
// update. This audit reads the canonical true residual supplied by Krylov.
class ColdPressureContinuityAudit final : public LinearConvergenceAudit {
 public:
  static constexpr double limit=32*std::numeric_limits<double>::epsilon();
  ColdPressureContinuityAudit(ConstFieldView density,ConstFieldView pressure,
      double reference,double dt,Span<const std::uint8_t> activity,
      PlanFingerprint fingerprint, bool fixed_pressure=false) noexcept
      : density_(density),pressure_(pressure),reference_(reference),dt_(dt),
        activity_(activity),fingerprint_(fingerprint),fixed_pressure_(fixed_pressure) {}
  LinearConvergenceAuditCertificate certificate() const noexcept override {
    return {fingerprint_};
  }
  Status evaluate(ConstFieldView solution,ConstFieldView residual,
      ReductionEngine& reductions,LinearConvergenceAuditResult& out) noexcept override {
    const auto cells=density_.interior;
    const auto count=std::size_t(cells.x)*cells.y*cells.z;
    auto status=reductions.consensus(
        fingerprint_ && std::isfinite(dt_) && dt_>0 && std::isfinite(reference_) &&
        valid_cell_view(density_,cells,0,1,0) && valid_cell_view(pressure_,cells,0,1,0) &&
        valid_cell_view(solution,cells,0,1,0) && valid_cell_view(residual,cells,0,1,0) &&
        ((!activity_.data && activity_.size==0) || (activity_.data && activity_.size==count))
            ? Status{} : Status{StatusCode::invalid_plan,17856});
    if(!status)return status;
    double local[2]{};std::size_t i{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
      if(activity_.size && activity_.data[i]==0)continue;
      const Int3 c{x,y,z};const double rho=density_.unchecked(c,0);
      const double p=reference_+pressure_.unchecked(c,0),dp=solution.unchecked(c,0);
      const double r=residual.unchecked(c,0);
      if(!(rho>0) || (!fixed_pressure_ && !(p>0)) || !std::isfinite(rho) || !std::isfinite(p) ||
          !std::isfinite(dp) || !std::isfinite(r)) {local[1]=1;continue;}
      const double updated=fixed_pressure_ ? rho : rho+(rho/p)*dp;
      if(!(updated>0) || !std::isfinite(updated)) {local[1]=1;continue;}
      const double metric=std::abs(r)*dt_/updated;
      if(!std::isfinite(metric))local[1]=1;
      else local[0]=std::max(local[0],metric);
    }
    double global[2]{};
    status=reductions.checked_max({local,2},{global,2});
    if(!status)return status;
    if(global[1])return {StatusCode::numerical_failure,17857};
    LinearConvergenceAuditResult candidate;
    candidate.metric=candidate.unscaled_metric=global[0];candidate.limit=limit;
    candidate.accepted=candidate.metric<=limit;
    out=candidate;
    return {};
  }
 private:
  ConstFieldView density_,pressure_;
  double reference_,dt_;
  Span<const std::uint8_t> activity_;
  PlanFingerprint fingerprint_;
  bool fixed_pressure_{};
};

inline bool assemble_cold_pressure_row(
    double volume, double dt, double density_pressure_derivative,
    double density_rate, const std::array<ColdPressureFace, 6>& faces,
    bool fluid, ColdPressureRow& out) noexcept {
  if (!std::isfinite(volume) || volume <= 0 || !std::isfinite(dt) || dt <= 0)
    return false;
  ColdPressureRow row;
  if (!fluid) {
    row.diagonal = 1;
    out = row;
    return true;
  }
  if (!std::isfinite(density_pressure_derivative) ||
      density_pressure_derivative < 0 || !std::isfinite(density_rate))
    return false;
  row.diagonal = density_pressure_derivative / dt;
  row.rhs = -density_rate;
  for (unsigned i = 0; i < 6; ++i) {
    const auto& f = faces[i];
    const double w = f.owner_lower_weight;
    if (!std::isfinite(f.projection) || f.projection < 0 || !std::isfinite(w) ||
        w < 0 || w > 1 || !std::isfinite(f.density_flux) ||
        !std::isfinite(f.mass_flux) || !std::isfinite(f.limiter_diffusion) ||
        f.limiter_diffusion < 0)
      return false;
    const bool lower = i % 2 == 0;
    const double sign = lower ? -1 : 1;
    const double neighbour_advection = lower ? w : -(1 - w);
    const double diagonal_advection = lower ? -(1 - w) : w;
    row.neighbour[i] =
        (f.projection +
         0.5 * (f.limiter_diffusion + neighbour_advection * f.density_flux)) /
        volume;
    row.diagonal +=
        (f.projection +
         0.5 * (f.limiter_diffusion + diagonal_advection * f.density_flux)) /
        volume;
    row.rhs -= sign * f.mass_flux / volume;
  }
  // REFERENCE applies the pressure IBM coefficient hook after press/compress/step.
  // Its scalar-flux hook must already have supplied zero blocked-face fluxes.
  for (unsigned i = 0; i < 6; ++i)
    if (faces[i].solid_neighbour) {
      if ((faces[i].mass_flux != 0 && !faces[i].prescribed_mass_flux) ||
          faces[i].density_flux != 0)
        return false;
      row.diagonal -= row.neighbour[i];
      row.neighbour[i] = 0;
    }
  if (!std::isfinite(row.diagonal) || row.diagonal <= 0 ||
      !std::isfinite(row.rhs))
    return false;
  for (double value : row.neighbour)
    if (!std::isfinite(value)) return false;
  out = row;
  return true;
}

inline double cold_pressure_flux_correction(double mass_flux, double projection,
                                            double lower_dp,
                                            double upper_dp) noexcept {
  return mass_flux - projection * (upper_dp - lower_dp);
}

// Keep density and drhodt relaxation identical. REFERENCE update.F90 uses 0.5;
// a full fixed-temperature pressure correction uses 1 and preserves the
// ideal-gas EOS when derivative=rho/p. The caller selects the stage convention.
inline bool correct_cold_pressure_density(double density, double density_rate,
                                          double derivative, double dp,
                                          double dt, double relaxation,
                                          double& corrected_density,
                                          double& corrected_rate) noexcept {
  if (!std::isfinite(density) || density <= 0 || !std::isfinite(density_rate) ||
      !std::isfinite(derivative) || derivative < 0 || !std::isfinite(dp) ||
      !std::isfinite(dt) || dt <= 0 || !std::isfinite(relaxation) ||
      relaxation <= 0 || relaxation > 1)
    return false;
  const double delta = relaxation * derivative * dp;
  const double rho = density + delta;
  const double rate = density_rate + delta / dt;
  if (!std::isfinite(rho) || rho <= 0 || !std::isfinite(rate)) return false;
  corrected_density = rho;
  corrected_rate = rate;
  return true;
}

// REFERENCE cmod followed by step: centre only the spatial matrix action.
// The source RHS is retained in full. storage is rho for per-volume rows,
// or rho*V for integrated rows; the caller supplies the intended time level.
inline bool time_centre_cold_row(const ColdPressureRow& spatial,
                                 double old_value,
                                 const std::array<double, 6>& old_neighbours,
                                 double storage, double dt,
                                 ColdPressureRow& output) noexcept {
  if (!std::isfinite(old_value) || !std::isfinite(storage) || storage <= 0 ||
      !std::isfinite(dt) || dt <= 0 || !std::isfinite(spatial.diagonal) ||
      !std::isfinite(spatial.rhs))
    return false;
  auto row = spatial;
  row.diagonal *= 0.5;
  for (unsigned f = 0; f < 6; ++f) {
    if (!std::isfinite(row.neighbour[f]) || !std::isfinite(old_neighbours[f]))
      return false;
    row.neighbour[f] *= 0.5;
    row.rhs += row.neighbour[f] * old_neighbours[f];
  }
  row.rhs -= row.diagonal * old_value;
  const double transient = storage / dt;
  row.diagonal += transient;
  row.rhs += transient * old_value;
  if (!std::isfinite(row.diagonal) || row.diagonal <= 0 ||
      !std::isfinite(row.rhs))
    return false;
  output = row;
  return true;
}

struct ColdTransportFace {
  double diffusion{}, lower_weight{}, mass_flux{};
};
// REFERENCE condif on an orthogonal grid, TVD disabled (momentum reference).
// This is the advective row; source and boundary elimination follow separately.
inline bool assemble_cold_transport_row(
    double volume, const std::array<ColdTransportFace, 6>& faces, double source,
    ColdPressureRow& output) noexcept {
  if (!std::isfinite(volume) || volume <= 0 || !std::isfinite(source))
    return false;
  ColdPressureRow row;
  row.rhs = source;
  for (unsigned f = 0; f < 6; ++f) {
    const auto& face = faces[f];
    if (!std::isfinite(face.diffusion) || face.diffusion < 0 ||
        !std::isfinite(face.lower_weight) || face.lower_weight < 0 ||
        face.lower_weight > 1 || !std::isfinite(face.mass_flux))
      return false;
    const double weight = f % 2 ? face.lower_weight - 1 : face.lower_weight;
    row.neighbour[f] = (face.diffusion + weight * face.mass_flux) / volume;
    row.diagonal += row.neighbour[f];
  }
  if (!std::isfinite(row.diagonal)) return false;
  output = row;
  return true;
}

// REFERENCE PDF path: step without cmod. An advective BE row uses old density
// for exact equivalence with conservative transport and BE continuity.
inline bool add_cold_backward_euler_storage(const ColdPressureRow& spatial,
                                            double old_value,
                                            double old_storage, double dt,
                                            ColdPressureRow& output) noexcept {
  if (!std::isfinite(old_value) || !std::isfinite(old_storage) ||
      old_storage <= 0 || !std::isfinite(dt) || dt <= 0)
    return false;
  auto row = spatial;
  const double storage = old_storage / dt;
  row.diagonal += storage;
  row.rhs += storage * old_value;
  for (double c : row.neighbour)
    if (!std::isfinite(c)) return false;
  if (!std::isfinite(row.diagonal) || row.diagonal <= 0 ||
      !std::isfinite(row.rhs))
    return false;
  output = row;
  return true;
}

struct ColdGridReport {
  std::uint64_t fluid{}, solid{}, cut_faces{}, inlet_faces{};
  double constant_error{}, signed_inlet_mass{};
};

// The pressure gradient response is independent of the CN weighting of
// density advection. Keep the two discretizations explicit: midpoint fixes
// dp at the physical face, full_step fixes it at the exterior cell centre.
enum class ColdProjection { midpoint, full_step };

inline Status fill_cold_pressure_ghosts(
    const PressureCorrectionBoundaryPlan& boundary, FieldView correction,
    ColdProjection projection) noexcept {
  auto status = boundary.fill_ghosts(correction);
  if (!status || projection == ColdProjection::midpoint) return status;
  const Int3 cells = boundary.certificate().local_cells;
  const int size[]{cells.x, cells.y, cells.z};
  for (unsigned a = 0; a < 3; ++a) {
    for (int high = 0; high < 2; ++high) {
      int c[3]{};
      c[a] = high ? size[a] : 0;
      PressureCorrectionFaceRule rule;
      status = boundary.face_rule(static_cast<CartesianAxis>(a),
                                  {c[0], c[1], c[2]}, rule);
      if (!status) return status;
      // A local edge can be an MPI interface or periodic wrap. The
      // physical face rule is uniform over each Cartesian boundary.
      if (!rule.is_nonperiodic_boundary() ||
          rule.kind != PressureCorrectionFaceKind::homogeneous_dirichlet)
        continue;
      c[a] = high ? size[a] : -1;
      const unsigned b = (a + 1) % 3, d = (a + 2) % 3;
      for (c[d] = 0; c[d] < size[d]; ++c[d])
        for (c[b] = 0; c[b] < size[b]; ++c[b])
          correction.unchecked({c[0], c[1], c[2]}, 0) = 0.0;
    }
  }
  return {};
}

inline Status eliminate_cold_boundaries(
    const PressureCorrectionBoundaryPlan& boundary, Int3 cells,
    std::vector<ColdPressureRow>& rows,
    ColdProjection projection = ColdProjection::midpoint) {
  std::size_t i{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++i) {
        const Int3 c{x, y, z};
        const int coord[]{x, y, z}, extent[]{cells.x, cells.y, cells.z};
        for (unsigned a = 0; a < 3; ++a)
          for (unsigned side = 0; side < 2; ++side) {
            if (coord[a] != (side ? extent[a] - 1 : 0)) continue;
            Int3 face = c;
            if (side) {
              if (a == 0)
                ++face.x;
              else if (a == 1)
                ++face.y;
              else
                ++face.z;
            }
            PressureCorrectionFaceRule rule;
            auto status =
                boundary.face_rule(static_cast<CartesianAxis>(a), face, rule);
            if (!status) return status;
            if (!rule.is_nonperiodic_boundary()) continue;
            const double coefficient = rows[i].neighbour[2 * a + side];
            if (rule.kind == PressureCorrectionFaceKind::homogeneous_neumann)
              rows[i].diagonal -= coefficient;
            else if (rule.kind ==
                     PressureCorrectionFaceKind::homogeneous_dirichlet) {
              // dp_ghost = -dp_owner doubles the face term. For a prescribed
              // zero exterior increment only the exterior column vanishes.
              if (projection == ColdProjection::midpoint)
                rows[i].diagonal += coefficient;
            } else
              return {StatusCode::invalid_plan, 17801};
            rows[i].neighbour[2 * a + side] = 0;
          }
        if (!std::isfinite(rows[i].diagonal) || rows[i].diagonal <= 0)
          return {StatusCode::numerical_failure, 17802};
      }
  return {};
}

// The exact pressure rows use residual per volume. Native MG stores an
// integrated finite-volume matrix, so apply its inverse to V*r.
class VolumeScaledPreconditioner final : public LinearPreconditioner {
 public:
  VolumeScaledPreconditioner(NativeCartesianMgPlan& mg,
                            const CartesianKernelPlan& kernels,
                            FieldView scratch)
      : mg_(mg), kernels_(kernels), scratch_(scratch) {}
  LinearPreconditionerCertificate certificate() const noexcept override {
    return mg_.certificate();
  }
  Status prepare_batch(const LinearPreconditionerBatchDescriptor& descriptor,
                       LinearPreconditionerBatchTicket& ticket) noexcept override {
    return mg_.prepare_batch(descriptor, ticket);
  }
  Status apply_prepared(ConstFieldView residual, FieldView correction,
                        std::uint32_t iteration,
                        const LinearPreconditionerBatchTicket& ticket) noexcept override {
    scale_residual(residual);
    return mg_.apply_prepared(as_const(scratch_), correction, iteration, ticket);
  }
  Status apply(ConstFieldView residual, FieldView correction,
               std::uint32_t iteration) noexcept override {
    scale_residual(residual);
    return mg_.apply(as_const(scratch_), correction, iteration);
  }
 private:
  void scale_residual(ConstFieldView residual) noexcept {
    const auto cells = residual.interior;
    for (int z=0; z<cells.z; ++z) for (int y=0; y<cells.y; ++y)
      for (int x=0; x<cells.x; ++x) {
        const Int3 c{x,y,z};
        scratch_.unchecked(c,0) = residual.unchecked(c,0)*cell_volume(kernels_,c);
      }
  }

  NativeCartesianMgPlan& mg_;
  const CartesianKernelPlan& kernels_;
  FieldView scratch_;
};

// Stream the coefficients consumed by SpMV without the RHS or unit rows.
// Keep the assembled matrix intact for factor checks and the final audit.
struct ColdStencilCoefficients {
  std::array<double,6> neighbour;
  double diagonal;
};

// Optional index for a single frozen solve. Each x-run has 1..63 rows
// of the same kind: identity, six real coefficients, or a boundary stencil.
// Never touch a zero-coefficient neighbour (its ghost may be undefined).
class ColdStencilRuns {
 public:
  void prepare(const std::vector<ColdPressureRow>& rows, Int3 cells,
               Span<std::uint8_t> scratch,
               Span<ColdStencilCoefficients> compact={}) noexcept {
    coefficients_=nullptr;
    runs_=nullptr;
    sparse_={};
    if (!scratch.data || scratch.size<rows.size()) return;
    if (cells.x <= 0 || cells.y <= 0 || cells.z <= 0 ||
        rows.size() != std::size_t(cells.x)*cells.y*cells.z) return;
    runs_=scratch.data;
    auto* next=scratch.data;
    if(compact.size>=rows.size()) coefficients_=compact.data;
    auto* dst=compact.data;
    std::size_t units{};
    for (std::size_t offset=0;offset<rows.size();offset+=cells.x) {
      unsigned code=0, length=0;
      for (int x=0;x<cells.x;++x) {
        const auto& r=rows[offset+x];
        const auto& a=r.neighbour;
        const unsigned mask=unsigned(a[0]!=0) | (unsigned(a[1]!=0)<<1) |
            (unsigned(a[2]!=0)<<2) | (unsigned(a[3]!=0)<<3) |
            (unsigned(a[4]!=0)<<4) | (unsigned(a[5]!=0)<<5);
        const unsigned kind=mask==63 ? 64 : mask==0 && r.diagonal==1. ? 128 : 0;
        if(coefficients_ && kind!=128) *dst++={a,r.diagonal};
        if (length && (kind!=code || length==63)) {
          *next++=static_cast<std::uint8_t>(code|length);
          if(code==128) units+=length;
          length=0;
        }
        code=kind;
        ++length;
      }
      *next++=static_cast<std::uint8_t>(code|length);
      if(code==128) units+=length;
    }
    // Dense ranks keep the branch-free sweep. On sparse partitions,
    // read the same byte stream backwards for the upper triangle.
    if(units>rows.size()/8)
      sparse_={runs_,static_cast<std::size_t>(next-runs_)};
  }
  Span<const std::uint8_t> sparse_runs() const noexcept { return sparse_; }
  bool available() const noexcept { return bool(runs_); }
  void apply(const std::vector<ColdPressureRow>& rows, Int3 cells,
             FieldView input, FieldView output) const noexcept {
    if(coefficients_) apply_rows<true>(coefficients_,cells,input,output);
    else apply_rows<false>(rows.data(),cells,input,output);
  }
 private:
  template<bool Compact,class Row>
  void apply_rows(const Row* row,Int3 cells,FieldView input,FieldView output) const noexcept {
    const auto sy=std::ptrdiff_t(input.stride_y), sz=std::ptrdiff_t(input.stride_z);
    const auto* run=runs_;
    for (int z=0;z<cells.z;++z) for (int y=0;y<cells.y;++y) {
      const auto* in=&input.unchecked({0,y,z},0);
      auto* out=&output.unchecked({0,y,z},0);
      for (int x=0;x<cells.x;) {
        const auto code=*run++;
        const int end=x+(code&63);
        if (code&128) {
          if constexpr (!Compact) row+=end-x;
          for (;x<end;++x) out[x]=in[x];
        } else if (code&64) {
          for (;x<end;++x,++row) {
            const auto& a=row->neighbour;
            double v=row->diagonal*in[x];
            v-=a[0]*in[x-1]; v-=a[1]*in[x+1];
            v-=a[2]*in[x-sy];v-=a[3]*in[x+sy];
            v-=a[4]*in[x-sz];v-=a[5]*in[x+sz];
            out[x]=v;
          }
        } else {
          for (;x<end;++x,++row) {
            const auto& a=row->neighbour;
            double v=row->diagonal*in[x];
            if(a[0]!=0)v-=a[0]*in[x-1];
            if(a[1]!=0)v-=a[1]*in[x+1];
            if(a[2]!=0)v-=a[2]*in[x-sy];
            if(a[3]!=0)v-=a[3]*in[x+sy];
            if(a[4]!=0)v-=a[4]*in[x-sz];
            if(a[5]!=0)v-=a[5]*in[x+sz];
            out[x]=v;
          }
        }
      }
    }
  }
  const ColdStencilCoefficients* coefficients_{};
  const std::uint8_t* runs_{};
  Span<const std::uint8_t> sparse_{};
};

// A prepared Krylov exchange still checks start and completion collectively.
// Enter locally before the solver's setup consensus. Leave before any
// ordinary halo operation, including the independent pressure flux audit.
class ColdKrylovExchange {
 public:
  ColdKrylovExchange() = default;
  ColdKrylovExchange(const ColdKrylovExchange&) = delete;
  ColdKrylovExchange& operator=(const ColdKrylovExchange&) = delete;
  Status enter(HaloEngine& halo) noexcept {
    const auto status=halo.enter_prepared_epoch();
    if(status) plan_=&halo;
    return status;
  }
  void close() noexcept {
    if(plan_) plan_->close_prepared_epoch(false,plan_->lowest_failing_rank());
    plan_=nullptr;
  }
  ~ColdKrylovExchange() { close(); }
 private:
  HaloEngine* plan_{};
};

class ColdPressureOperator final : public LinearOperator {
  ColdStencilRuns runs_;
  bool checked_halo_{};
 public:
  // Caller owns the epoch and its collective entry agreement.
  void use_checked_halo() noexcept { checked_halo_=true; }
  Span<const std::uint8_t> sparse_runs() const noexcept { return runs_.sparse_runs(); }
  void prepare_fixed_stencil(Span<std::uint8_t> scratch,
                              ColdStencilRuns* previous=nullptr,bool same=false,
                              Span<ColdStencilCoefficients> compact={}) noexcept {
    if(previous && same && previous->available()) runs_=*previous;
    else {
      runs_.prepare(rows_,cells_,scratch,compact);
      if(previous) *previous=runs_;
    }
  }
  ColdPressureOperator(const std::vector<ColdPressureRow>& rows, Int3 cells,
                       HaloEngine& halo, LinearIdentity identity,
                       LinearOperatorClass kind = LinearOperatorClass::nonsymmetric)
      : rows_(rows), cells_(cells), halo_(halo), identity_(identity), kind_(kind) {}
  LinearOperatorCertificate certificate() const noexcept override {
    return {identity_, kind_ == LinearOperatorClass::spd ? UINT64_C(0x49434347504f5031) : UINT64_C(0x434f4c44504f5031), cells_, kind_};
  }
  LinearOperatorFailureProvenance failure_provenance() const noexcept override {
    return failure_;
  }
  Status apply(FieldView input, FieldView output) const noexcept override {
    return evaluate(input,output,false);
  }
  Status residual(FieldView input, FieldView output) const noexcept {
    return evaluate(input,output,true);
  }

 private:
  Status evaluate(FieldView input, FieldView output, bool include_rhs) const noexcept {
    failure_ = {};
    Status status;
    if (checked_halo_) {
      status = halo_.exchange_prepared_checked(140U, {&input, 1U});
    } else {
      HaloTicket ticket;
      status = halo_.begin(140U, {&input, 1U}, ticket);
      if (status) status = halo_.finish(ticket, {&input, 1U});
    }
    if (!status) {
      failure_ = {status, LinearOperatorStatusScope::collective,
                  halo_.lowest_failing_rank()};
      return status;
    }
    if (!include_rhs && runs_.available()) {
      runs_.apply(rows_,cells_,input,output);
      return {};
    }
    std::size_t i{};
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x, ++i) {
          const auto& row = rows_[i];
          const Int3 c{x, y, z};
          const Int3 neighbour[] = {{x - 1, y, z}, {x + 1, y, z},
                                    {x, y - 1, z}, {x, y + 1, z},
                                    {x, y, z - 1}, {x, y, z + 1}};
          if(include_rhs) {
            std::array<double,6> values{};
            for(unsigned f=0;f<6;++f)
              if(row.neighbour[f]!=0) values[f]=input.unchecked(neighbour[f],0);
            output.unchecked(c,0)=cold_row_residual(row,input.unchecked(c,0),values);
          } else {
            double value = row.diagonal * input.unchecked(c, 0);
            for (unsigned f = 0; f < 6; ++f)
              if (row.neighbour[f] != 0)
                value -= row.neighbour[f] * input.unchecked(neighbour[f], 0);
            output.unchecked(c, 0) = value;
          }
        }
    return {};
  }

 private:
  const std::vector<ColdPressureRow>& rows_;
  Int3 cells_;
  HaloEngine& halo_;
  LinearIdentity identity_;
  LinearOperatorClass kind_;
  mutable LinearOperatorFailureProvenance failure_{};
};

// Rank-local DILU: REFERENCE uses a local incomplete-factorization pressure
// preconditioner. Retain opposite-direction coefficient products here since
// compress and volume normalization make the C++ pressure rows nonsymmetric.
// A block DILU drops couplings at rank cuts. In a nominally one-dimensional
// flow those local sweeps can manufacture a small transverse velocity
// gradient. The nonlinear SGS clock in dyn711 can distinguish even that
// perturbation. Use the same pointwise scaling on all ranks when the
// assembled operator admits a strong bound on ||I - D^{-1} A||_inf.
// The matrix, original residual and Krylov stopping test do not change.
class ColdDiagonalScaling final : public LinearPreconditioner {
 public:
  ColdDiagonalScaling(const std::vector<ColdPressureRow>& rows,
                      Int3 cells, LinearIdentity identity) noexcept
      : rows_(rows), cells_(cells), identity_(identity) {}

  static bool admitted(double global_ratio) noexcept {
    return global_ratio >= 0.0 && global_ratio <= 0.5;
  }

  static Status maximum_ratio(const std::vector<ColdPressureRow>& rows,
                              double& ratio) noexcept {
    double maximum{};
    for (const auto& row : rows) {
      if (!(row.diagonal > 0.0) || !std::isfinite(row.diagonal))
        return {StatusCode::numerical_failure, 17803};
      double sum{};
      for (double value : row.neighbour) sum += std::abs(value);
      const double current = sum / row.diagonal;
      if (!std::isfinite(current))
        return {StatusCode::numerical_failure, 17803};
      maximum = std::max(maximum, current);
    }
    ratio = maximum;
    return {};
  }

  LinearPreconditionerCertificate certificate() const noexcept override {
    return {identity_, UINT64_C(0x434f4c4444494147),
            LinearPreconditionerClass::fixed_general};
  }

  Status apply(ConstFieldView input, FieldView output,
               std::uint32_t) noexcept override {
    if (rows_.size() != std::size_t(cells_.x) * cells_.y * cells_.z)
      return {StatusCode::invalid_plan, 17803};
    std::size_t i{};
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x, ++i)
          output.unchecked({x, y, z}, 0) =
              input.unchecked({x, y, z}, 0) / rows_[i].diagonal;
    return {};
  }

 private:
  const std::vector<ColdPressureRow>& rows_;
  Int3 cells_;
  LinearIdentity identity_;
};

class ColdPressureDilu final : public LinearPreconditioner {
 public:
  // Each sweep streams exactly one half row. Storage belongs to the caller.
  struct Sweep { double x, y, z, inv; };
  static_assert(2*sizeof(Sweep)==sizeof(ColdPressureRow));
  void reset_identity(LinearIdentity identity) noexcept { identity_=identity; }
  std::uint64_t owned_payload_bytes() const noexcept {
    return inverse_.capacity()*sizeof(double)+matrix_.capacity()*sizeof(ColdPressureRow);
  }
  ColdPressureDilu(const std::vector<ColdPressureRow>& rows, Int3 cells,
                   LinearIdentity identity,bool reuse_matrix=false,
                   std::vector<Sweep>* directional=nullptr, bool direct=false)
      : rows_(rows),
        cells_(cells),
        identity_(identity),
        inverse_(direct && directional && !reuse_matrix ? 0 : rows.size()),matrix_(reuse_matrix && !directional ? rows.size() : 0),
        packed_(directional),reuse_packed_(directional && reuse_matrix),
        direct_(direct && directional && !reuse_matrix) {}
  bool reused_last_prepare() const noexcept {return reused_;}
  // Borrow the matching operator's index only for this solve. The factor
  // cache can survive a step, but the shared index cannot.
  void bind_stencil(const ColdPressureOperator& op) noexcept {
    sparse_=op.sparse_runs();
  }
  Status prepare() {
    sparse_={};
    reused_=false;
    if(packed_ && packed_->size()!=2*rows_.size())
      return {StatusCode::invalid_plan,17803};
    if(valid_ && reuse_packed_) {
      bool same=true;
      for(std::size_t i=0;i<rows_.size() && same;++i) {
        const auto& a=(*packed_)[i];
        const auto& b=(*packed_)[rows_.size()+i];
        const auto& q=rows_[i];
        same=q.diagonal==inverse_[i] &&
             q.neighbour[0]==a.x && q.neighbour[1]==b.x &&
             q.neighbour[2]==a.y && q.neighbour[3]==b.y &&
             q.neighbour[4]==a.z && q.neighbour[5]==b.z;
      }
      if(same){reused_=true;return {};}
    }
    if(valid_ && !packed_ && matrix_.size()==rows_.size()) {
      bool same=true;
      for(std::size_t i=0;i<rows_.size() && same;++i) {
        same=rows_[i].diagonal==matrix_[i].diagonal;
        for(unsigned a=0;a<6 && same;++a)same=rows_[i].neighbour[a]==matrix_[i].neighbour[a];
      }
      if(same){reused_=true;return {};}
    }
    valid_=false;
    if (direct_) {
      // One-shot factors. All dependencies are earlier lower entries.
      // Failed preparations are never applied. A retry rewrites the prefix.
      const std::size_t sy=cells_.x, sz=sy*cells_.y;
      auto* lower=packed_->data();
      auto* upper=lower+rows_.size();
      std::size_t i=0;
      for(int z=0;z<cells_.z;++z) for(int y=0;y<cells_.y;++y)
        for(int x=0;x<cells_.x;++x,++i) {
          const auto& a=rows_[i].neighbour;
          double d=rows_[i].diagonal;
          if(x) d-=a[0]*upper[i-1].x*lower[i-1].inv;
          if(y) d-=a[2]*upper[i-sy].y*lower[i-sy].inv;
          if(z) d-=a[4]*upper[i-sz].z*lower[i-sz].inv;
          if(!std::isfinite(d) || d<=0)
            return {StatusCode::numerical_failure,17803};
          const double inv=1/d;
          lower[i]={a[0],a[2],a[4],inv};
          upper[i]={a[1],a[3],a[5],inv};
        }
      return {};
    }
    const std::size_t stride[]{1, std::size_t(cells_.x),
                               std::size_t(cells_.x) * cells_.y};
    std::size_t i{};
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x, ++i) {
          const int c[]{x, y, z};
          double diagonal = rows_[i].diagonal;
          for (unsigned a = 0; a < 3; ++a)
            if (c[a] > 0)
              diagonal -= rows_[i].neighbour[2 * a] *
                          rows_[i - stride[a]].neighbour[2 * a + 1] *
                          inverse_[i - stride[a]];
          if (!std::isfinite(diagonal) || diagonal <= 0)
            return {StatusCode::numerical_failure, 17803};
          inverse_[i] = 1 / diagonal;
        }
    if(packed_) {
      // Preserve the original diagonal for the exact reuse test. A new
      // factorization overwrites inverse_ in forward dependency order.
      for(std::size_t k=0;k<rows_.size();++k) {
        const auto& a=rows_[k].neighbour;
        (*packed_)[k]={a[0],a[2],a[4],inverse_[k]};
        (*packed_)[rows_.size()+k]={a[1],a[3],a[5],inverse_[k]};
        inverse_[k]=rows_[k].diagonal;
      }
      valid_=reuse_packed_;
    }
    if(!matrix_.empty()){std::copy(rows_.begin(),rows_.end(),matrix_.begin());valid_=true;}
    return {};
  }
  LinearPreconditionerCertificate certificate() const noexcept override {
    return {identity_, 0x434f4c4444494c55ULL,
            LinearPreconditionerClass::fixed_general};
  }
  Status apply(ConstFieldView input, FieldView output,
               std::uint32_t) noexcept override {
    if(packed_ && sparse_.data) return apply_sparse(input,output);
    if(packed_) {
      // Carry the adjacent x value in a register. The order of the three
      // additions, local boundary treatment and pivot divisions is unchanged.
      const auto sy=static_cast<std::ptrdiff_t>(output.stride_y);
      const auto sz=static_cast<std::ptrdiff_t>(output.stride_z);
      const Sweep* a=packed_->data();
      for(int z=0;z<cells_.z;++z)for(int y=0;y<cells_.y;++y) {
        auto* out=&output.unchecked({0,y,z},0);
        const auto* in=&input.unchecked({0,y,z},0);
        double carry{};
        for(int x=0;x<cells_.x;++x,++a) {
          double v=in[x];
          if(x)v+=a->x*carry;
          if(y)v+=a->y*out[x-sy];
          if(z)v+=a->z*out[x-sz];
          out[x]=carry=v*a->inv;
        }
      }
      a=packed_->data()+packed_->size();
      for(int z=cells_.z-1;z>=0;--z)for(int y=cells_.y-1;y>=0;--y) {
        auto* out=&output.unchecked({0,y,z},0);
        double carry{};
        for(int x=cells_.x-1;x>=0;--x) {
          --a;
          double v{};
          if(x+1<cells_.x)v+=a->x*carry;
          if(y+1<cells_.y)v+=a->y*out[x+sy];
          if(z+1<cells_.z)v+=a->z*out[x+sz];
          out[x]=carry=out[x]+v*a->inv;
        }
      }
      return {};
    }
    std::size_t i{};
    for (int z = 0; z < cells_.z; ++z)
      for (int y = 0; y < cells_.y; ++y)
        for (int x = 0; x < cells_.x; ++x, ++i) {
          const auto& r = rows_[i];
          double v = input.unchecked({x, y, z}, 0);
          if (x > 0) v += r.neighbour[0] * output.unchecked({x - 1, y, z}, 0);
          if (y > 0) v += r.neighbour[2] * output.unchecked({x, y - 1, z}, 0);
          if (z > 0) v += r.neighbour[4] * output.unchecked({x, y, z - 1}, 0);
          output.unchecked({x, y, z}, 0) = v * inverse_[i];
        }
    i = rows_.size();
    for (int z = cells_.z - 1; z >= 0; --z)
      for (int y = cells_.y - 1; y >= 0; --y)
        for (int x = cells_.x - 1; x >= 0; --x) {
          --i;
          const auto& r = rows_[i];
          double v{};
          if (x + 1 < cells_.x)
            v += r.neighbour[1] * output.unchecked({x + 1, y, z}, 0);
          if (y + 1 < cells_.y)
            v += r.neighbour[3] * output.unchecked({x, y + 1, z}, 0);
          if (z + 1 < cells_.z)
            v += r.neighbour[5] * output.unchecked({x, y, z + 1}, 0);
          output.unchecked({x, y, z}, 0) += v * inverse_[i];
        }
    return {};
  }

 private:
  Status apply_sparse(ConstFieldView input,FieldView output) const noexcept {
    // Only an exact unit diagonal with six zero neighbours has code 128.
    // The forward sweep copies its input and the backward update is zero.
    // Preserve the bordering x carry even for a one-sided neighbouring row.
    const auto sy=static_cast<std::ptrdiff_t>(output.stride_y);
    const auto sz=static_cast<std::ptrdiff_t>(output.stride_z);
    const Sweep* a=packed_->data();
    auto* run=sparse_.data;
    for(int z=0;z<cells_.z;++z) for(int y=0;y<cells_.y;++y,a+=cells_.x) {
      auto* out=&output.unchecked({0,y,z},0);
      const auto* in=&input.unchecked({0,y,z},0);
      double carry{};
      for(int x=0;x<cells_.x;) {
        const auto code=*run++;
        int end=x+(code&63);
        if(code&128) {
          for(;x<end;++x) out[x]=in[x]+0.;
          carry=out[end-1];
          continue;
        }
        while(end<cells_.x && !(*run&128)) end+=*run++&63;
        for(;x<end;++x) {
          double v=in[x];
          if(x)v+=a[x].x*carry;
          if(y)v+=a[x].y*out[x-sy];
          if(z)v+=a[x].z*out[x-sz];
          out[x]=carry=v*a[x].inv;
        }
      }
    }
    a=packed_->data()+packed_->size();
    run=sparse_.data+sparse_.size;
    for(int z=cells_.z-1;z>=0;--z) for(int y=cells_.y-1;y>=0;--y) {
      a-=cells_.x;
      auto* out=&output.unchecked({0,y,z},0);
      double carry{};
      for(int x=cells_.x;x>0;) {
        const auto code=*--run;
        int start=x-(code&63);
        if(code&128) {
          x=start;
          carry=out[x];
          continue;
        }
        while(start>0 && !(run[-1]&128)) start-=*--run&63;
        while(x>start) {
          --x;
          double v{};
          if(x+1<cells_.x)v+=a[x].x*carry;
          if(y+1<cells_.y)v+=a[x].y*out[x+sy];
          if(z+1<cells_.z)v+=a[x].z*out[x+sz];
          out[x]=carry=out[x]+v*a[x].inv;
        }
      }
    }
    return {};
  }
  const std::vector<ColdPressureRow>& rows_;
  Int3 cells_;
  LinearIdentity identity_;
  std::vector<double> inverse_;
  std::vector<ColdPressureRow> matrix_;
  std::vector<Sweep>* packed_{};
  Span<const std::uint8_t> sparse_{};
  bool reuse_packed_{};
  bool direct_{};
  bool valid_{},reused_{};
};

// REFERENCE enables momentum VLS above its isothermal Mach threshold.
// Freeze one globally agreed choice for the whole nonlinear time step.
inline bool cold_momentum_uses_tvd(double isothermal_mach) noexcept {
  return isothermal_mach > 0.60;
}

struct ColdMomentumClosureReport {
  std::uint64_t solid_rows{}, cut_links{}, physical_links{};
};
// Reuse the authoritative Hundun pressure, stress, IBM and fixed-face residual.
// Replace its BDF/convection splitting with a frozen advective CN matrix.
template <bool ReuseGeometry>
inline Status close_cold_momentum_rows_impl(
    const CartesianKernelPlan& kernels, MeshPatch patch, Int3 global_cells,
    const EBTopology* topology, const BoundaryPlan& boundary,
    const EquationStateView& state, const EquationAssemblyContext& context,
    const EquationSystemView& reference,
    std::array<std::vector<ColdPressureRow>, 3>& rows,
    ColdMomentumClosureReport& report, ConvectionScheme reference_convection,
    bool reference_momentum_tvd) {
  const auto cells = patch.cells;
  if (!valid_mass_source(state.mass_source,state.mass_source.identity,
                         context.time,cells))
    return {StatusCode::invalid_plan,17810};
  const auto count = std::size_t(cells.x) * cells.y * cells.z;
  for (auto& r : rows) r.resize(count);
  const auto coord = [](Int3 c, unsigned a) {
    return a == 0 ? c.x : a == 1 ? c.y : c.z;
  };
  std::array<bool, 3> periodic{};
  for (unsigned axis = 0; axis < 3; ++axis) {
    const BoundaryFacePlan* rule{};
    const auto status = boundary.face(static_cast<CartesianFace>(2 * axis), rule);
    if (!status || !rule) return {StatusCode::invalid_plan, 17811};
    periodic[axis] = rule->periodic;
  }
  const auto fluid = [&](Int3 c) {
    const Int3 g{c.x + patch.begin.x, c.y + patch.begin.y, c.z + patch.begin.z};
    return !topology || topology->is_fluid_stencil(g);
  };
  std::size_t index{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++index) {
        const Int3 c{x, y, z};
        if (!fluid(c)) {
          report.solid_rows += 3;
          for (auto& r : rows) {
            r[index] = {};
            r[index].diagonal = 1;
          }
          continue;
        }
        const double volume = cell_volume(kernels, c),
                     rho = state.density.trial.unchecked(c, 0),
                     old_rho = state.density.accepted.unchecked(c, 0);
        const Int3 nb[] = {{x - 1, y, z}, {x + 1, y, z}, {x, y - 1, z},
                           {x, y + 1, z}, {x, y, z - 1}, {x, y, z + 1}};
        std::array<ColdTransportFace, 6> faces;
        unsigned cut_mask{}, boundary_mask{};
        double div{}, outgoing{}, diffusion_sum{};
        for (unsigned f = 0; f < 6; ++f) {
          unsigned a = f / 2;
          auto axis = static_cast<CartesianAxis>(a);
          const Int3 lower = f % 2 ? c : nb[f], upper = f % 2 ? nb[f] : c;
          double ds = centre_coordinate(kernels, axis, coord(upper, a)) -
                      centre_coordinate(kernels, axis, coord(lower, a));
          double weight = (centre_coordinate(kernels, axis, coord(upper, a)) -
                           face_coordinate(kernels, axis, coord(upper, a))) /
                          ds;
          double diffusion = a == 0 ? reference.x_coefficient.unchecked(upper)
                             : a == 1
                                 ? reference.y_coefficient.unchecked(upper)
                                 : reference.z_coefficient.unchecked(upper);
          double flux = a == 0   ? context.mass_flux.x.unchecked(upper)
                        : a == 1 ? context.mass_flux.y.unchecked(upper)
                                 : context.mass_flux.z.unchecked(upper);
          faces[f] = {diffusion, weight, flux};
          diffusion_sum += diffusion;
          div += (f % 2 ? 1 : -1) * flux / volume;
          outgoing += std::max((f % 2 ? 1 : -1) * flux, 0.0);
          if (!fluid(nb[f])) {
            ++report.cut_links;
            if constexpr (ReuseGeometry) cut_mask |= 1U << f;
          }
          if constexpr (ReuseGeometry) {
            // upper is the same Cartesian face used in boundary elimination.
            const int g = coord(upper, a) + coord(patch.begin, a);
            if (g == 0 || g == coord(global_cells, a)) boundary_mask |= 1U << f;
          }
        }
        ColdPressureRow base;
        if (!assemble_cold_transport_row(volume, faces, 0, base))
          return {StatusCode::invalid_plan, 17810};
        for (unsigned component = 0; component < 3; ++component) {
          ColdPressureRow spatial = base;
          double convection_correction{};
          if (reference_convection != ConvectionScheme::central2 || reference_momentum_tvd) {
            auto limited_faces = faces;
            for (unsigned f = 0; f < 6; ++f) {
              const unsigned a = f / 2;
              const auto axis = static_cast<CartesianAxis>(a);
              const Int3 lower = f % 2 ? c : nb[f];
              const Int3 upper = f % 2 ? nb[f] : c;
              const int global_face = coord(upper, a) + coord(patch.begin, a);
              // Keep prescribed physical/IBM source faces in the native
              // boundary operator. Periodic faces share the interior policy.
              if (!fluid(lower) || !fluid(upper) ||
                  (!periodic[a] && (global_face <= 0 ||
                   global_face >= coord(global_cells, a)))) continue;
              const auto offset = [a](Int3 p, int d) {
                (a == 0 ? p.x : a == 1 ? p.y : p.z) += d;
                return p;
              };
              const Int3 before = offset(lower, -1), after = offset(upper, 1);
              const auto value_at = [&](Int3 p) {
                return state.velocity.trial.unchecked(p, component);
              };
              const auto gradient = [&](Int3 lo, Int3 hi) {
                return (value_at(hi) - value_at(lo)) /
                    (centre_coordinate(kernels, axis, coord(hi, a)) -
                     centre_coordinate(kernels, axis, coord(lo, a)));
              };
              const double weight = faces[f].lower_weight;
              const double flux = faces[f].mass_flux;
              const double limiter = reference_momentum_tvd
                  ? cold_pressure_limiter_diffusion(
                        gradient(before, lower), gradient(lower, upper),
                        gradient(upper, after), weight, flux,
                        fluid(lower) && fluid(upper) && fluid(after),
                        1e-30, std::numeric_limits<double>::epsilon())
                  : 0.0;
              const double extra = std::max(0.0, limiter - faces[f].diffusion);
              limited_faces[f].diffusion += extra;
              double native_face{};
              auto status = reconstruct_cartesian_convection_face(
                  kernels, reference_convection, state.velocity.trial,
                  component, axis, upper, flux, native_face);
              if (!status) return status;
              const double central = weight * value_at(lower) +
                                     (1 - weight) * value_at(upper);
              convection_correction += (f % 2 ? 1 : -1) *
                  (flux * (central - native_face) -
                   extra * (value_at(upper) - value_at(lower))) / volume;
            }
            if (!assemble_cold_transport_row(volume, limited_faces, 0, spatial))
              return {StatusCode::invalid_plan, 17810};
          }
          const double value = state.velocity.trial.unchecked(c, component);
          const double unsteady =
              context.bdf.a0 * rho * value +
              context.bdf.a1 * old_rho *
                  state.velocity.accepted.unchecked(c, component) +
              context.bdf.a2 * state.density.previous.unchecked(c, 0) *
                  state.velocity.previous.unchecked(c, component);
          const double wall_source_diagonal =
              reference.diagonal.unchecked(c, component) -
              context.bdf.a0 * rho * volume - diffusion_sum - outgoing;
          spatial.diagonal += wall_source_diagonal / volume;
          // With mass exchange, conservative CN momentum contains
          // U_mid*S_mass. Centre this frozen coefficient with the spatial
          // action, retaining the full physical momentum-source RHS.
          const double mass_rate = mass_source_rate(state.mass_source,c);
          spatial.diagonal += mass_rate;
          if constexpr (ReuseGeometry) {
            // Cut links affect the off-diagonals only, after assembling the
            // diagonal. Use exactly the topology decision counted above.
            if (cut_mask)
              for (unsigned f = 0; f < 6; ++f)
                if (cut_mask & (1U << f)) spatial.neighbour[f] = 0;
          } else {
            for (unsigned f = 0; f < 6; ++f)
              if (!fluid(nb[f])) spatial.neighbour[f] = 0;
          }
          double action = spatial.diagonal * value;
          for (unsigned f = 0; f < 6; ++f)
            if (spatial.neighbour[f])
              action -= spatial.neighbour[f] *
                        state.velocity.trial.unchecked(nb[f], component);
          const double advective_residual =
              reference.residual.unchecked(c, component) / volume - unsteady -
              value * (div - mass_rate) + convection_correction;
          spatial.rhs = action - advective_residual;
          const unsigned face_count = ReuseGeometry && !boundary_mask ? 0U : 6U;
          for (unsigned f = 0; f < face_count; ++f) {
            unsigned a = f / 2;
            if constexpr (ReuseGeometry) {
              if (!(boundary_mask & (1U << f))) continue;
            } else {
              Int3 face = f % 2 ? nb[f] : c;
              int global_face = coord(face, a) + coord(patch.begin, a);
              if (global_face != 0 && global_face != coord(global_cells, a))
                continue;
            }
            const BoundaryFacePlan* rule{};
            auto status = boundary.face(static_cast<CartesianFace>(f), rule);
            if (!status || !rule) return {StatusCode::invalid_plan, 17811};
            if (rule->periodic) continue;
            bool dirichlet{};
            switch (rule->flow_kind) {
              case BoundaryKind::symmetry:
                dirichlet = component == a;
                break;
              case BoundaryKind::no_slip_wall:
              case BoundaryKind::velocity_inlet:
              case BoundaryKind::mass_flow_inlet:
                dirichlet = true;
                break;
              case BoundaryKind::pressure_outlet:
                dirichlet = component != a &&
                    boundary.allow_backflow().data[rule->flow_parameter] != 0 &&
                    (f % 2 ? 1.0 : -1.0) *
                        state.velocity.trial.unchecked(c, a) < 0.0;
                break;
              case BoundaryKind::zero_gradient_mass_outlet:
                dirichlet = false;
                break;
              default:
                return {StatusCode::invalid_plan, 17812};
            }
            const double coefficient = spatial.neighbour[f];
            if (dirichlet) {
              const double boundary_value =
                  0.5 *
                  (value + state.velocity.trial.unchecked(nb[f], component));
              spatial.diagonal += coefficient;
              spatial.rhs += 2 * coefficient * boundary_value;
            } else
              spatial.diagonal -= coefficient;
            spatial.neighbour[f] = 0;
            ++report.physical_links;
          }
          std::array<double, 6> old;
          for (unsigned f = 0; f < 6; ++f)
            old[f] = state.velocity.accepted.unchecked(nb[f], component);
          if (!time_centre_cold_row(
                  spatial, state.velocity.accepted.unchecked(c, component), old,
                  0.5 * (rho + old_rho), context.dt, rows[component][index]))
            return {StatusCode::numerical_failure, 17813};
        }
      }
  return {};
}

inline Status close_cold_momentum_rows(
    const CartesianKernelPlan& kernels, MeshPatch patch, Int3 global_cells,
    const EBTopology* topology, const BoundaryPlan& boundary,
    const EquationStateView& state, const EquationAssemblyContext& context,
    const EquationSystemView& reference,
    std::array<std::vector<ColdPressureRow>, 3>& rows,
    ColdMomentumClosureReport& report, ConvectionScheme reference_convection,
    bool reference_momentum_tvd) {
  // P5 momentum: select once per closure, never inside a cell loop.
  const char* const mode = std::getenv("HF_P5_FLOW");
  const auto close_rows = mode && mode[0] == '1' && mode[1] == '\0'
      ? close_cold_momentum_rows_impl<true> : close_cold_momentum_rows_impl<false>;
  return close_rows(kernels, patch, global_cells, topology, boundary, state,
                    context, reference, rows, report, reference_convection,
                    reference_momentum_tvd);
}

inline constexpr double kColdEosRoundoff =
    16 * std::numeric_limits<double>::epsilon();

// The pressure update and density-authoritative refresh share one EOS
// roundoff contract. A perturbation update followed by an absolute-pressure
// rebase can span multiple density ULPs inside that existing contract.
// Retaining its valid pressure avoids a reciprocal refresh/correction cycle.
inline double cold_density_pressure_candidate(double density, double psi,
    double previous, double evaluated,
    double maximum_pressure_change = std::numeric_limits<double>::infinity()) noexcept {
  if (std::isfinite(density) && density>0 && std::isfinite(psi) && psi>0 &&
      std::isfinite(previous) && previous>0 &&
      std::abs(previous-evaluated)<=maximum_pressure_change &&
      std::abs(previous*psi-density)<=kColdEosRoundoff*density)
    return previous;
  return evaluated;
}

// Upwind implicit splitting; the retained full residual supplies the higher
// order convection, temperature conduction, pressure and viscous work.
inline Status close_cold_enthalpy_rows(
    const CartesianKernelPlan& kernels, MeshPatch patch, Int3 global_cells,
    const EBTopology* topology, const BoundaryPlan& boundary,
    const EquationStateView& state, const EquationAssemblyContext& context,
    const EquationSystemView& reference, std::vector<ColdPressureRow>& rows,
    bool continuity_reduced = true) {
  auto cells = patch.cells;
  const double response = context.enthalpy_midpoint ? 0.5 : 1.0;
  if (!valid_mass_source(state.mass_source,state.mass_source.identity,
                         context.time,cells))
    return {StatusCode::invalid_plan,17814};
  rows.resize(std::size_t(cells.x) * cells.y * cells.z);
  const auto coord = [](Int3 c, unsigned a) {
    return a == 0 ? c.x : a == 1 ? c.y : c.z;
  };
  const auto fluid = [&](Int3 c) {
    Int3 g{c.x + patch.begin.x, c.y + patch.begin.y, c.z + patch.begin.z};
    return !topology || topology->is_fluid_stencil(g);
  };
  std::size_t index{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++index) {
        Int3 c{x, y, z};
        if (!fluid(c)) {
          rows[index] = {};
          rows[index].diagonal = 1;
          rows[index].rhs = 0;
          continue;
        }
        double volume = cell_volume(kernels, c),
               rho = state.density.trial.unchecked(c, 0),
               rho_old = state.density.accepted.unchecked(c, 0),
               h = state.enthalpy.trial.unchecked(c, 0);
        const Int3 nb[] = {{x - 1, y, z}, {x + 1, y, z}, {x, y - 1, z},
                           {x, y + 1, z}, {x, y, z - 1}, {x, y, z + 1}};
        std::array<ColdTransportFace, 6> faces;
        std::array<double, 6> physical_diffusion;
        double div{}, diffusion_sum{};
        for (unsigned f = 0; f < 6; ++f) {
          unsigned a = f / 2;
          auto axis = static_cast<CartesianAxis>(a);
          Int3 lower = f % 2 ? c : nb[f], upper = f % 2 ? nb[f] : c;
          double ds = centre_coordinate(kernels, axis, coord(upper, a)) -
                      centre_coordinate(kernels, axis, coord(lower, a));
          double weight = (centre_coordinate(kernels, axis, coord(upper, a)) -
                           face_coordinate(kernels, axis, coord(upper, a))) /
                          ds;
          double diffusion = a == 0 ? reference.x_coefficient.unchecked(upper)
                             : a == 1
                                 ? reference.y_coefficient.unchecked(upper)
                                 : reference.z_coefficient.unchecked(upper);
          double flux = a == 0   ? context.mass_flux.x.unchecked(upper)
                        : a == 1 ? context.mass_flux.y.unchecked(upper)
                                 : context.mass_flux.z.unchecked(upper);
          physical_diffusion[f] = diffusion;
          diffusion_sum += diffusion;
          div += (f % 2 ? 1 : -1) * flux / volume;
          double upwind_diffusion =
              context.mixture_transport ? 0.0 :
              (flux >= 0 ? 1 - weight : weight) * std::abs(flux);
          faces[f] = {diffusion + response * upwind_diffusion, weight, response * flux};
        }
        ColdPressureRow spatial;
        if (!assemble_cold_transport_row(volume, faces, 0, spatial))
          return {StatusCode::invalid_plan, 17814};
        spatial.diagonal += (reference.diagonal.unchecked(c, 0) -
                             context.bdf.a0 * rho * volume - diffusion_sum) /
                            volume;
        for (unsigned f = 0; f < 6; ++f) {
          const unsigned face_axis=f/2;
          const Int3 source_face=f%2 ? nb[f] : c;
          double prescribed{};
          if (context.mixture_transport && context.immersed_interface &&
              context.immersed_interface->prescribed_face_flux(
                  static_cast<CartesianAxis>(face_axis),source_face,prescribed)) {
            // The prescribed inlet enthalpy is independent of fluid h.
            // Remove the central conservative-face derivative; retain the
            // -h*div(phi) term paired with old-density advective storage.
            const double owner=f%2 ? faces[f].lower_weight : 1.0-faces[f].lower_weight;
            const double outward_flux=(f%2 ? 1.0 : -1.0)*faces[f].mass_flux;
            spatial.diagonal-=owner*outward_flux/volume;
          }
          if (!fluid(nb[f])) {
            spatial.diagonal -= physical_diffusion[f] / volume;
            spatial.neighbour[f] = 0;
            continue;
          }
          unsigned a = f / 2;
          Int3 face = f % 2 ? nb[f] : c;
          int global_face = coord(face, a) + coord(patch.begin, a);
          if (global_face != 0 && global_face != coord(global_cells, a))
            continue;
          const BoundaryFacePlan* rule{};
          auto status = boundary.face(static_cast<CartesianFace>(f), rule);
          if (!status || !rule) return {StatusCode::invalid_plan, 17815};
          if (rule->periodic) continue;
          const auto kind = boundary.flow_at(static_cast<CartesianFace>(f),c);
          bool dirichlet = kind == BoundaryKind::velocity_inlet ||
                           kind == BoundaryKind::mass_flow_inlet ||
                           rule->thermal_kind == BoundaryKind::isothermal_wall ||
                           (kind == BoundaryKind::pressure_outlet &&
                            boundary.allow_backflow().data[rule->flow_parameter] != 0 &&
                            (f % 2 ? 1.0 : -1.0) *
                                state.velocity.trial.unchecked(c, a) < 0.0);
          if (dirichlet)
            spatial.diagonal += context.mixture_transport
                ? spatial.neighbour[f] : physical_diffusion[f] / volume;
          else
            spatial.diagonal -= spatial.neighbour[f];
          spatial.neighbour[f] = 0;
        }
        // R_h - h_theta*C has storage rho_(1-theta)*(h-h_old)/dt.
        // The endpoint response of h_theta, including mass sources, is theta.
        if (!add_cold_backward_euler_storage(spatial,0.0,
                                             response*rho_old+(1-response)*rho,
                                             context.dt,rows[index]))
          return {StatusCode::numerical_failure,17816};
        // Solve for delta-h. Its residual scale is independent of a constant
        // formation-enthalpy offset in h and in the absolute-state RHS.
        // This is rhs - A*h, using the conservative residual directly to
        // retain accuracy when the two absolute-state terms nearly cancel.
        const double mass_rate=mass_source_rate(state.mass_source,c);
        const double continuity=(rho-rho_old)/context.dt+div-mass_rate;
        rows[index].diagonal+=response*mass_rate;
        rows[index].rhs=-reference.residual.unchecked(c,0)/volume;
        if (continuity_reduced) {
          const double transported_h = context.enthalpy_midpoint
              ? context.enthalpy_midpoint->enthalpy.unchecked(c,0) : h;
          rows[index].rhs+=transported_h*continuity;
        } else {
          // Undo the advective mass row operation for the conservative
          // defect solve, including its diagonal derivative at fixed rho.
          rows[index].diagonal+=response*continuity;
        }
        if (!std::isfinite(rows[index].diagonal) || rows[index].diagonal<=0 ||
            !std::isfinite(rows[index].rhs))
          return {StatusCode::numerical_failure,17816};
      }
  return {};
}

inline bool assemble_midpoint_cold_grid(
    const CartesianKernelPlan& kernels, MeshPatch patch, Int3 global_cells,
    const EBTopology* topology, const BoundaryPlan& boundary,
    ConstFieldView rho, ConstFieldView old_rho, ConstFieldView velocity,
    ConstFieldView old_velocity, ConstFieldView pressure,
    double reference_pressure, double dt, ConstFaceFluxView prescribed_flux,
    std::vector<ColdPressureRow>& rows, ColdGridReport& report,
    std::vector<std::array<ColdPressureFace, 6>>* saved_faces = nullptr,
    ConservativeMassSourceView mass_source = {}, RevisionToken time = 0,
    bool fixed_pressure = false,
    ColdProjection projection = ColdProjection::midpoint,
    bool mirror_wall_pressure = false) {
  const auto cells = patch.cells;
  const bool full_step = projection == ColdProjection::full_step;
  const double projection_dt = full_step ? dt : 0.5 * dt;
  if (!valid_cell_view(rho, cells, 0, 1, 1) ||
      !valid_cell_view(old_rho, cells, 0, 1, 1) ||
      !valid_cell_view(velocity, cells, 0, 3, 1) ||
      !valid_cell_view(old_velocity, cells, 0, 3, 1) ||
      !valid_cell_view(pressure, cells, 0, 1, 2) ||
      !valid_mass_source(mass_source,mass_source.identity,time,cells))
    return false;
  rows.resize(std::size_t(cells.x) * cells.y * cells.z);
  if (saved_faces) saved_faces->resize(rows.size());
  const bool share_interior=saved_faces && cold_flow_reuse();
  const std::size_t pitches[]{1U,std::size_t(cells.x),std::size_t(cells.x)*cells.y};
  const auto index = [](Int3 c, unsigned axis) {
    return axis == 0 ? c.x : axis == 1 ? c.y : c.z;
  };
  const auto shift = [](Int3 c, unsigned axis, int amount) {
    if (axis == 0)
      c.x += amount;
    else if (axis == 1)
      c.y += amount;
    else
      c.z += amount;
    return c;
  };
  const auto fluid = [&](Int3 c) {
    const Int3 g{c.x + patch.begin.x, c.y + patch.begin.y, c.z + patch.begin.z};
    return !topology || topology->is_fluid_stencil(g);
  };
  const auto derivative = [&](Int3 c) {
    return fixed_pressure ? 0. : rho.unchecked(c, 0) /
           (reference_pressure + pressure.unchecked(c, 0));
  };
  const auto midpoint_velocity = [&](Int3 c) {
    std::array<double, 3> value{};
    for (unsigned a = 0; a < 3; ++a)
      value[a] =
          0.5 * (velocity.unchecked(c, a) + old_velocity.unchecked(c, a));
    return value;
  };
  const auto midpoint_rho = [&](Int3 c) {
    return 0.5 * (rho.unchecked(c, 0) + old_rho.unchecked(c, 0));
  };
  std::size_t ordinal{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++ordinal) {
        const Int3 cell{x, y, z};
        std::array<ColdPressureFace, 6> faces{};
        const bool active = fluid(cell);
        double density_divergence{};
        if (active) {
          ++report.fluid;
          for (unsigned a = 0; a < 3; ++a)
            for (unsigned side = 0; side < 2; ++side) {
              const auto axis = static_cast<CartesianAxis>(a);
              const Int3 lo = shift(cell, a, side == 0 ? -1 : 0),
                         hi = shift(lo, a, 1), face = hi;
              auto& f = faces[2 * a + side];
              // Both adjacent rows see the same globally oriented midpoint
              // flux. Only the already assembled, local fluid neighbour can
              // own it. Keep all cut, patch and exterior paths independent.
              if (share_interior && !side && index(cell,a)>0 && fluid(lo)) {
                f=(*saved_faces)[ordinal-pitches[a]][2*a+1];
                density_divergence += -1 * f.density_flux;
                continue;
              }
              const double distance =
                  centre_coordinate(kernels, axis, index(hi, a)) -
                  centre_coordinate(kernels, axis, index(lo, a));
              f.owner_lower_weight =
                  (centre_coordinate(kernels, axis, index(hi, a)) -
                   face_coordinate(kernels, axis, index(face, a))) /
                  distance;
              const double area = face_area(kernels, axis, face);
              f.projection = projection_dt * area / distance;
              f.solid_neighbour = !fluid(side == 0 ? lo : hi);
              if (f.solid_neighbour) {
                ++report.cut_faces;
                f.mass_flux = a == 0   ? prescribed_flux.x.unchecked(face)
                              : a == 1 ? prescribed_flux.y.unchecked(face)
                                       : prescribed_flux.z.unchecked(face);
                if (f.mass_flux != 0) {
                  f.prescribed_mass_flux = true;
                  ++report.inlet_faces;
                  report.signed_inlet_mass += (side ? 1 : -1) * f.mass_flux;
                }
                continue;
              }
              const int global_face = index(face, a) + index(patch.begin, a);
              if (global_face == 0 || global_face == index(global_cells, a)) {
                const BoundaryFacePlan* rule{};
                if (!boundary.face(
                        static_cast<CartesianFace>(2 * a + (global_face != 0)),
                        rule) ||
                    !rule)
                  return false;
                if (rule->flow_kind == BoundaryKind::pressure_outlet) {
                  // The thermophysical closure stores the physical outlet
                  // material in the exterior slot. At fixed p and frozen h/Y
                  // its density has zero pressure-correction response.
                  const Int3 exterior = global_face == 0 ? lo : hi;
                  const auto ul = midpoint_velocity(lo), uh = midpoint_velocity(hi);
                  const double density = full_step
                      ? f.owner_lower_weight * midpoint_rho(lo) +
                            (1 - f.owner_lower_weight) * midpoint_rho(hi)
                      : midpoint_rho(exterior);
                  f.mass_flux = density * area *
                      (f.owner_lower_weight * ul[a] +
                       (1 - f.owner_lower_weight) * uh[a]);
                  continue;
                }
                if (rule->flow_kind == BoundaryKind::velocity_inlet) {
                  // The exterior density is the current physical p/T/Y
                  // inlet state. Refresh the prescribed flux on each outer
                  // solve as pressure changes; accepted phi is only history.
                  const Int3 exterior = global_face == 0 ? lo : hi;
                  f.prescribed_mass_flux = true;
                  f.mass_flux = rho.unchecked(exterior, 0) * area *
                      (f.owner_lower_weight * velocity.unchecked(lo, a) +
                       (1 - f.owner_lower_weight) * velocity.unchecked(hi, a));
                  continue;
                }
                if (!rule->periodic &&
                    rule->flow_kind !=
                        BoundaryKind::zero_gradient_mass_outlet &&
                    rule->flow_kind != BoundaryKind::pressure_outlet) {
                  f.prescribed_mass_flux = true;
                  f.mass_flux = a == 0   ? prescribed_flux.x.unchecked(face)
                                : a == 1 ? prescribed_flux.y.unchecked(face)
                                         : prescribed_flux.z.unchecked(face);
                  continue;
                }
              }
              std::array<double, 3> oriented_area{};
              oriented_area[a] = area;
              const auto ul = midpoint_velocity(lo), uh = midpoint_velocity(hi);
              f.mass_flux = cold_coefficient_face_flux(
                  midpoint_rho(lo), midpoint_rho(hi), f.owner_lower_weight, ul,
                  uh, oriented_area, false);
              f.density_flux = cold_coefficient_face_flux(
                  derivative(lo), derivative(hi), f.owner_lower_weight, ul, uh,
                  oriented_area, false);
              const auto gradient = [&](Int3 p0, Int3 p1) {
                const double ds =
                    centre_coordinate(kernels, axis, index(p1, a)) -
                    centre_coordinate(kernels, axis, index(p0, a));
                return (pressure.unchecked(p1, 0) - pressure.unchecked(p0, 0)) /
                       ds;
              };
              const Int3 before = shift(lo, a, -1), after = shift(hi, a, 1);
              // Collocated pressure/velocity coupling (d2pds on an orthogonal
              // mesh). Centre gradients use fluid values only at IBM cuts.
              // The midpoint mass flux responds with dt/2 to an endpoint
              // pressure change, matching f.projection in the correction.
              const double face_gradient = gradient(lo, hi);
              if (!full_step) {
                // The first interior face uses the centred secant across
                // each cell. On a grid-aligned wall, reflect the fluid centre
                // and copy its pressure as at an exterior Neumann face.
                const auto at_wall = [&](Int3 owner) {
                  if (!mirror_wall_pressure) return face_gradient;
                  return (pressure.unchecked(hi, 0) - pressure.unchecked(lo, 0)) /
                         (distance + cell_width(kernels, axis, index(owner, a)));
                };
                const double lower_gradient = fluid(before)
                    ? gradient(before, hi) : at_wall(lo);
                const double upper_gradient = fluid(after)
                    ? gradient(lo, after) : at_wall(hi);
                f.mass_flux += 0.5 * dt * area *
                    (0.5 * (lower_gradient + upper_gradient) - face_gradient);
              }
              // The upwind pressure gradient has the same material
              // authority as mixture transport. A missing fluid donor uses
              // full upwind diffusion; solid placeholder pressure contributes
              // to neither the gradient nor the resulting matrix.
              const bool positive = f.density_flux > 0.0;
              const bool upstream_fluid = positive ? fluid(before) : fluid(after);
              if (upstream_fluid) {
                f.limiter_diffusion = cold_pressure_limiter_diffusion(
                    positive ? gradient(before, lo) : 0.0, face_gradient,
                    positive ? 0.0 : gradient(hi, after),
                    f.owner_lower_weight, f.density_flux, true, 1e-30,
                    std::numeric_limits<double>::epsilon());
              } else {
                f.limiter_diffusion =
                    (positive ? 1.0-f.owner_lower_weight : f.owner_lower_weight) *
                    std::abs(f.density_flux);
              }
              density_divergence += (side ? 1 : -1) * f.density_flux;
            }
        } else
          ++report.solid;
        const double volume = cell_volume(kernels, cell);
        const double d = active ? derivative(cell) : 0;
        const double rate =
            active ? (rho.unchecked(cell, 0) - old_rho.unchecked(cell, 0)) / dt -
                         mass_source_rate(mass_source,cell)
                   : 0;
        if (!assemble_cold_pressure_row(volume, dt, d, rate, faces, active,
                                        rows[ordinal]))
          return false;
        if (saved_faces) (*saved_faces)[ordinal] = faces;
        if (active) {
          const auto& row = rows[ordinal];
          double response = row.diagonal, scale = std::abs(row.diagonal);
          for (double q : row.neighbour) {
            response -= q;
            scale += std::abs(q);
          }
          const double expected = d / dt + 0.5 * density_divergence / volume;
          report.constant_error = std::max(
              report.constant_error, std::abs(response - expected) /
                                         std::max(scale, std::abs(expected)));
        }
      }
  return true;
}

}  // namespace hundun::detail
