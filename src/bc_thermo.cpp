// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "boundary.hpp"

#include "data_view_interval_detail.hpp"

#include "physics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

namespace hundun {
namespace {

constexpr std::uint32_t kClosureInput = 736U;
constexpr std::uint32_t kClosureState = 737U;
constexpr std::size_t kOutputCount = 8U;
constexpr std::uint64_t kFnvOffset = UINT64_C(1469598103934665603);
constexpr std::uint64_t kFnvPrime = UINT64_C(1099511628211);

std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept {
  hash ^= value;
  hash *= kFnvPrime;
  return hash;
}

std::uint64_t nonzero(std::uint64_t value) noexcept {
  return value == 0U ? 1U : value;
}

std::uint64_t double_bits(double value) noexcept {
  std::uint64_t bits = 0U;
  static_assert(sizeof(bits) == sizeof(value));
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

std::uint64_t surface_digest(Span<const double> values) noexcept {
  std::uint64_t hash = kFnvOffset;
  for (std::size_t i = 0; i < values.size; ++i)
    hash = hash_mix(hash, double_bits(values.data[i]));
  return nonzero(hash);
}

bool surface_overlap(Span<const double> left, Span<const double> right) noexcept {
  if (!left.size || !right.size) return false;
  if (!left.data || !right.data || left.size > UINTPTR_MAX / sizeof(double) ||
      right.size > UINTPTR_MAX / sizeof(double)) return true;
  const auto a = reinterpret_cast<std::uintptr_t>(left.data);
  const auto b = reinterpret_cast<std::uintptr_t>(right.data);
  const auto na = left.size * sizeof(double), nb = right.size * sizeof(double);
  if (na > UINTPTR_MAX - a || nb > UINTPTR_MAX - b) return true;
  return a < b + nb && b < a + na;
}

std::uint64_t mix_int3(std::uint64_t hash, Int3 value) noexcept {
  hash = hash_mix(hash,
                  static_cast<std::uint32_t>(value.x));
  hash = hash_mix(hash,
                  static_cast<std::uint32_t>(value.y));
  return hash_mix(hash, static_cast<std::uint32_t>(value.z));
}

std::uint64_t mix_view_identity(std::uint64_t hash,
                                ConstFieldView view) noexcept {
  hash = hash_mix(
      hash, static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(
                view.base)));
  hash = mix_int3(hash, view.interior);
  hash = mix_int3(hash, view.ghosts);
  hash = hash_mix(hash, view.components);
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  hash = hash_mix(hash, view.component_stride);
  hash = hash_mix(hash, view.replica);
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.revision);
  hash = hash_mix(hash, view.storage_identity);
  return hash_mix(hash, view.revision_domain);
}

std::uint64_t mix_view_storage_lineage(std::uint64_t hash,
                                       ConstFieldView view) noexcept {
  hash = hash_mix(
      hash, static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(
                view.base)));
  hash = mix_int3(hash, view.interior);
  hash = mix_int3(hash, view.ghosts);
  hash = hash_mix(hash, view.components);
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  hash = hash_mix(hash, view.component_stride);
  hash = hash_mix(hash, view.replica);
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.storage_identity);
  return hash_mix(hash, view.revision_domain);
}

bool same(Int3 left, Int3 right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

template <class T>
bool valid_scalar_view(BasicFieldView<T> view, Int3 interior,
                       Int3 ghosts) noexcept {
  detail::FieldStorageInterval interval{};
  return view.base != nullptr && same(view.interior, interior) &&
         same(view.ghosts, ghosts) && view.components == 1U &&
         view.revision != 0U && view.storage_identity != 0U &&
         view.revision_domain != 0U &&
         detail::field_storage_interval(view, interval);
}

bool matches(BoundaryGhostFieldAuthority authority,
             ConstFieldView view) noexcept {
  return authority.base == view.base && authority.replica == view.replica &&
         authority.field == view.field && authority.revision == view.revision &&
         authority.storage == view.storage_identity &&
         authority.revision_domain == view.revision_domain &&
         authority.base != nullptr && authority.revision != 0U &&
         authority.storage != 0U &&
         authority.revision_domain != 0U;
}

bool matches_legacy(BoundaryGhostFieldAuthority authority,
                    ConstFieldView view) noexcept {
  return authority.field == view.field && authority.revision == view.revision &&
         authority.storage == view.storage_identity &&
         authority.revision_domain == view.revision_domain &&
         authority.revision != 0U && authority.storage != 0U &&
         authority.revision_domain != 0U;
}

bool distinct_field(FieldId field, ConstFieldView pressure,
                    ConstFieldView enthalpy,
                    Span<const ConstFieldView> species) noexcept {
  if (field == pressure.field || field == enthalpy.field) return false;
  for (std::size_t index = 0U; index < species.size; ++index) {
    if (field == species.data[index].field) return false;
  }
  return true;
}

bool finite_positive(double value) noexcept {
  return std::isfinite(value) && value > 0.0;
}

bool physical_faces(const BoundaryPlan &boundary,
                    std::array<bool, 6U> &physical) noexcept {
  for (std::size_t face_index = 0U; face_index < physical.size();
       ++face_index) {
    const BoundaryFacePlan *face = nullptr;
    if (!boundary.face(static_cast<CartesianFace>(face_index), face) ||
        face == nullptr) {
      return false;
    }
    physical[face_index] = face->local_owner && !face->periodic;
  }
  return true;
}

template <class Visitor>
Status visit_box(Int3 begin, Int3 end, Visitor &visitor) noexcept {
  for (std::int32_t z = begin.z; z < end.z; ++z) {
    for (std::int32_t y = begin.y; y < end.y; ++y) {
      for (std::int32_t x = begin.x; x < end.x; ++x) {
        const Status status = visitor(Int3{x, y, z});
        if (!status) return status;
      }
    }
  }
  return {};
}

// Visit each locally owned physical ghost exactly once.  X shells own every
// admissible x corner, Y shells own only x-interior cells, and Z shells own
// only x/y-interior cells.  Thus MPI/periodic corners are excluded and the
// work is O(surface * reach), not O(padded volume).
template <class Visitor>
Status for_each_physical_ghost(
    Int3 interior, Int3 ghosts, const std::array<bool, 6U> &physical,
    Visitor &&visitor) noexcept {
  const std::int32_t y_begin = physical[2U] ? -ghosts.y : 0;
  const std::int32_t y_end =
      physical[3U] ? interior.y + ghosts.y : interior.y;
  const std::int32_t z_begin = physical[4U] ? -ghosts.z : 0;
  const std::int32_t z_end =
      physical[5U] ? interior.z + ghosts.z : interior.z;
  if (physical[0U]) {
    const Status status = visit_box(
        {-ghosts.x, y_begin, z_begin}, {0, y_end, z_end}, visitor);
    if (!status) return status;
  }
  if (physical[1U]) {
    const Status status = visit_box(
        {interior.x, y_begin, z_begin},
        {interior.x + ghosts.x, y_end, z_end}, visitor);
    if (!status) return status;
  }
  if (physical[2U]) {
    const Status status = visit_box(
        {0, -ghosts.y, z_begin}, {interior.x, 0, z_end}, visitor);
    if (!status) return status;
  }
  if (physical[3U]) {
    const Status status = visit_box(
        {0, interior.y, z_begin},
        {interior.x, interior.y + ghosts.y, z_end}, visitor);
    if (!status) return status;
  }
  if (physical[4U]) {
    const Status status = visit_box(
        {0, 0, -ghosts.z}, {interior.x, interior.y, 0}, visitor);
    if (!status) return status;
  }
  if (physical[5U]) {
    const Status status = visit_box(
        {0, 0, interior.z},
        {interior.x, interior.y, interior.z + ghosts.z}, visitor);
    if (!status) return status;
  }
  return {};
}

struct ThermophysicalGhostDigests {
  std::uint64_t primitive{kFnvOffset};
  std::uint64_t density{kFnvOffset};
};

struct MaterialFaceCell {
  bool selected{};
  CartesianFace face{};
  Int3 mirror{};
  Int3 owner{};
  bool pressure_outlet{};
  double wall_temperature{};
  bool use_primitive_trace() const noexcept {
    return pressure_outlet || wall_temperature > 0.;
  }
};

MaterialFaceCell material_face_cell(const BoundaryPlan &boundary,
    BoundaryThermophysicalClosureKind kind, Int3 cell, Int3 n,
    bool include_primitive_trace) noexcept {
  if (kind != BoundaryThermophysicalClosureKind::physical_inlet_face) return {};
  const std::int32_t indices[]{cell.x,cell.y,cell.z};
  const std::int32_t extents[]{n.x,n.y,n.z};
  for (std::size_t axis=0U;axis<3U;++axis) {
    const auto i=indices[axis], extent=extents[axis];
    if (i>=0 && i<extent) continue;
    const auto face=static_cast<CartesianFace>(2U*axis+(i>=extent ? 1U : 0U));
    const BoundaryFacePlan* face_plan{};
    if (!boundary.face(face,face_plan) || !face_plan || !face_plan->local_owner ||
        face_plan->periodic) continue;
    const bool outlet = include_primitive_trace && boundary.pressure_driven_backflow() &&
        face_plan->flow_kind == BoundaryKind::pressure_outlet;
    const bool wall = include_primitive_trace &&
        face_plan->thermal_kind == BoundaryKind::isothermal_wall;
    if (!outlet && !wall && !boundary.has_thermophysical_inlet_face(face)) continue;
    // Corners extend a single physical face trace with clamped tangential
    // coordinates; do not invent an EOS state by composing inlet mirrors.
    Int3 mirror{std::clamp(cell.x,0,n.x-1),std::clamp(cell.y,0,n.y-1),
                std::clamp(cell.z,0,n.z-1)};
    if (boundary.wall_background(face,mirror)) continue;
    Int3 owner=mirror;
    // Allocation padding can exceed the compiled primitive stencil reach.
    // Extend a filled trace, never certify an unfilled padding value as a BC.
    const auto layer=std::min(i<0 ? -i : i-extent+1,
                             static_cast<std::int32_t>(boundary.required_ghost_width()));
    const auto source=i<0 ? -layer : extent-1+layer;
    const auto reflected=i<0 ? layer-1 : extent-layer;
    if (axis==0U) { mirror.x=source; owner.x=reflected; }
    else if (axis==1U) { mirror.y=source; owner.y=reflected; }
    else { mirror.z=source; owner.z=reflected; }
    const double tw=wall ? boundary.temperature_targets().data[face_plan->thermal_parameter] : 0.;
    return {true,face,mirror,owner,outlet,tw};
  }
  return {};
}

std::uint64_t mix_primitive_cell(std::uint64_t hash,
    const BoundaryThermophysicalGhostBinding &binding, Int3 cell) noexcept {
  hash=mix_int3(hash,cell);
  hash=hash_mix(hash,double_bits(binding.pressure_perturbation.unchecked(cell,0U)));
  hash=hash_mix(hash,double_bits(binding.enthalpy.unchecked(cell,0U)));
  for (std::size_t s=0U;s<binding.independent_species.size;++s)
    hash=hash_mix(hash,double_bits(binding.independent_species.data[s].unchecked(cell,0U)));
  return hash;
}

void mix_ghost_digests(const BoundaryPlan &boundary, ThermophysicalGhostDigests &digests,
                       const BoundaryThermophysicalGhostBinding &binding,
                       Int3 cell) noexcept {
  digests.primitive = mix_int3(digests.primitive, cell);
  digests.primitive = hash_mix(
      digests.primitive,
      double_bits(binding.pressure_perturbation.unchecked(cell, 0U)));
  digests.primitive = hash_mix(
      digests.primitive, double_bits(binding.enthalpy.unchecked(cell, 0U)));
  for (std::size_t species = 0U;
       species < binding.independent_species.size; ++species) {
    digests.primitive = hash_mix(
        digests.primitive,
        double_bits(
            binding.independent_species.data[species].unchecked(cell, 0U)));
  }
  digests.density = mix_int3(digests.density, cell);
  digests.density = hash_mix(
      digests.density, double_bits(binding.density.unchecked(cell, 0U)));
  const auto trace=material_face_cell(boundary,binding.closure_kind,cell,
                                   binding.enthalpy.interior,true);
  if (trace.selected) {
    digests.primitive=mix_primitive_cell(digests.primitive,binding,trace.mirror);
    digests.primitive=mix_primitive_cell(digests.primitive,binding,trace.owner);
  }
}

ThermophysicalGhostDigests thermophysical_ghost_digests(
    const BoundaryPlan &boundary, const BoundaryThermophysicalGhostBinding &binding, Int3 interior,
    Int3 ghosts, const std::array<bool, 6U> &physical) noexcept {
  ThermophysicalGhostDigests digests;
  const Status visited = for_each_physical_ghost(
      interior, ghosts, physical, [&](Int3 cell) noexcept {
        mix_ghost_digests(boundary, digests, binding, cell);
        return Status{};
      });
  (void)visited;
  digests.primitive = nonzero(digests.primitive);
  digests.density = nonzero(digests.density);
  return digests;
}

std::uint64_t consumer_binding(
    const BoundaryPlan &boundary,
    const BoundaryThermophysicalGhostBinding &binding) noexcept {
  std::uint64_t hash = kFnvOffset;
  hash = hash_mix(hash, boundary.local_layout_fingerprint());
  hash = hash_mix(hash, static_cast<std::uint8_t>(binding.closure_kind));
  hash = hash_mix(hash, double_bits(binding.pressure_reference));
  hash = mix_view_identity(hash, binding.pressure_perturbation);
  hash = mix_view_identity(hash, binding.enthalpy);
  hash = hash_mix(hash, binding.independent_species.size);
  for (std::size_t species = 0U;
       species < binding.independent_species.size; ++species) {
    hash = mix_view_identity(hash,
                             binding.independent_species.data[species]);
  }
  hash = mix_view_identity(hash, binding.density);
  return nonzero(hash);
}

// For a prescribed physical face h_g = 2 h_f - h_i. Cancellation in
// (h_g + h_i)/2 can put an exact table endpoint outside the bracket.
// Accept that endpoint only when it reproduces the stored ghost exactly.
// The transported state, the EOS interval and its inversion stay unchanged.
Status inlet_thermo(const ThermodynamicsPlan& plan, double pressure,
                    ConstFieldView field, const MaterialFaceCell& trace,
                    Span<const double> species, ThermoState& state) noexcept {
  const double mirror = field.unchecked(trace.mirror, 0U);
  const double owner = field.unchecked(trace.owner, 0U);
  const double h = 0.5 * mirror + 0.5 * owner;
  ThermoInversionDiagnostic proof;
  const auto status = plan.evaluate(pressure, h, species, {}, state,
                                    std::numeric_limits<double>::quiet_NaN(), &proof);
  if (status || proof.outcome != ThermoInversionOutcome::enthalpy_out_of_range ||
      !std::isfinite(mirror) || !std::isfinite(owner) ||
      !(proof.minimum_enthalpy < proof.maximum_enthalpy))
    return status;
  const double end = h < proof.minimum_enthalpy ? proof.minimum_enthalpy : proof.maximum_enthalpy;
  if (!(h < proof.minimum_enthalpy || h > proof.maximum_enthalpy) ||
      2.0 * end - owner != mirror)
    return status;
  return plan.evaluate(pressure, end, species, {}, state);
}

Status evaluate_cell(
    const BoundaryPlan &boundary, const ThermodynamicsPlan &thermodynamics, const TransportPlan &transport,
    const BoundaryThermophysicalGhostInput &input, Int3 cell,
    std::array<double, kTransportedScalarLimit> &composition,
    std::array<double, kOutputCount> &values) noexcept {
  for (std::size_t species = 0U; species < input.independent_species.size;
       ++species) {
    composition[species] =
        input.independent_species.data[species].unchecked(cell, 0U);
  }
  double perturbation = input.pressure_perturbation.unchecked(cell, 0U);
  const auto trace=material_face_cell(boundary,input.closure_kind,cell,input.enthalpy.interior,true);
  double enthalpy = trace.selected ? 0. : input.enthalpy.unchecked(cell, 0U);
  ThermoState owner_thermo;
  if (trace.selected) {
    const Int3 n=input.enthalpy.interior, owner=trace.owner;
    if (owner.x<0 || owner.y<0 || owner.z<0 || owner.x>=n.x || owner.y>=n.y || owner.z>=n.z)
      return {StatusCode::invalid_plan,kClosureInput};
    for (std::size_t s=0U;s<input.independent_species.size;++s)
      composition[s]=input.independent_species.data[s].unchecked(owner,0U);
    Status checked=thermodynamics.evaluate(
        input.pressure_reference+input.pressure_perturbation.unchecked(owner,0U),
        input.enthalpy.unchecked(owner,0U),
        {composition.data(),input.independent_species.size},{},owner_thermo);
    if (!checked) return checked;
    const auto spans=boundary.spans();
    for (std::size_t s=0U;s<input.independent_species.size;++s) {
      const auto view=input.independent_species.data[s];
      if (trace.use_primitive_trace()) {
        // Recover the face composition from the authorised Y stencil.
        // This is the owner value at impermeable, noncatalytic walls.
        composition[s] = 0.5 * (view.unchecked(trace.mirror, 0U) + composition[s]);
        continue;
      }
      bool found=false;
      for (std::size_t j=0U;j<spans.size;++j) {
        const auto &span=spans.data[j];
        if (span.face!=trace.face || span.stage!=BoundaryStage::scalar || span.field!=view.field) continue;
        if (span.relation!=BoundaryRelation::dirichlet ||
            (span.value_source!=BoundaryValueSource::compiled_scalar &&
             span.value_source!=BoundaryValueSource::resolved_scalar) ||
            span.parameter>=boundary.scalar_targets().size)
          return {StatusCode::invalid_plan,kClosureInput};
        if (span.value_source==BoundaryValueSource::compiled_scalar) {
          const double target=boundary.scalar_targets().data[span.parameter];
          if (view.unchecked(trace.mirror,0U)!=2.0*target-composition[s])
            return {StatusCode::numerical_failure,kClosureState};
          composition[s]=target;
        } else {
          // A labelled external inlet has a distinct value on each face cell.
          // Its authorized mirror and owner recover that physical trace.
          composition[s]=0.5*view.unchecked(trace.mirror,0U)+
                         0.5*composition[s];
        }
        found=true;
        break;
      }
      if (!found) return {StatusCode::invalid_plan,kClosureInput};
    }
    // The resolved h target is encoded by the already-authorized mirror.
    // Unlike Y, it may vary over a total/static-state inlet face.
    perturbation=0.5*input.pressure_perturbation.unchecked(trace.mirror,0U)+
                 0.5*input.pressure_perturbation.unchecked(owner,0U);
    if (trace.wall_temperature > 0.) {
      // The h mirror can be outside the NASA table. Recreate the physical
      // wall h at the specified T and this layer's composition. Use reflected
      // temperatures only as differences in the conductive stencil.
      double cp{}, gas{};
      checked=thermodynamics.mixture_enthalpy(trace.wall_temperature,
          {composition.data(),input.independent_species.size},enthalpy,cp,gas);
      if (!checked) return checked;
    } else if (trace.pressure_outlet) {
      enthalpy=0.5*input.enthalpy.unchecked(trace.mirror,0U)+
               0.5*input.enthalpy.unchecked(owner,0U);
    }
  }
  const double pressure_absolute = thermodynamics.eos_pressure(input.pressure_reference + perturbation);
  if (!std::isfinite(input.pressure_reference) ||
      !std::isfinite(perturbation) || !finite_positive(pressure_absolute) ||
      !std::isfinite(enthalpy)) {
    return {StatusCode::numerical_failure, kClosureState};
  }

  const Span<const double> fractions{composition.data(),
                                     input.independent_species.size};
  ThermoState thermo;
  Status status = trace.selected && !trace.use_primitive_trace()
      ? inlet_thermo(thermodynamics, pressure_absolute, input.enthalpy, trace, fractions, thermo)
      : thermodynamics.evaluate(pressure_absolute, enthalpy, fractions, Real3{}, thermo);
  if (!status) return status;
  MolecularTransportState molecular;
  status = transport.evaluate(thermo.temperature, fractions, molecular);
  if (!status) return status;
  const double conductivity_over_cp = molecular.conductivity / thermo.cp;
  if (!finite_positive(thermo.rho) || !finite_positive(thermo.temperature) ||
      !finite_positive(thermo.cp) || !finite_positive(thermo.drho_dp_hY) ||
      !std::isfinite(thermo.drho_dh_pY) || thermo.drho_dh_pY >= 0.0 ||
      !finite_positive(molecular.viscosity) ||
      !finite_positive(molecular.conductivity) ||
      !finite_positive(conductivity_over_cp)) {
    return {StatusCode::numerical_failure, kClosureState};
  }
  values = {thermo.rho,
            trace.selected ? 2.0*thermo.temperature-owner_thermo.temperature : thermo.temperature,
            thermo.cp,
            thermo.drho_dp_hY,
            thermo.drho_dh_pY,
            molecular.viscosity,
            molecular.conductivity,
            conductivity_over_cp};
  return {};
}

}  // namespace

bool BoundaryPlan::has_thermophysical_inlet_face(CartesianFace selected) const noexcept {
  const BoundaryFacePlan *plan=nullptr;
  if (!face(selected,plan) || plan==nullptr || !plan->local_owner || plan->periodic) return false;
  const auto kind=plan->flow_kind;
  if (kind!=BoundaryKind::velocity_inlet && !plan->metered() &&
      kind!=BoundaryKind::static_state_inlet && kind!=BoundaryKind::total_state_inlet) return false;
  bool pressure=false, enthalpy=false;
  for (const auto &span : spans_) {
    if (span.face!=selected) continue;
    if (span.stage==BoundaryStage::pressure)
      pressure=span.relation==BoundaryRelation::zero_gradient;
    if (span.stage==BoundaryStage::enthalpy)
      enthalpy=span.relation==BoundaryRelation::dirichlet;
  }
  if (!pressure || !enthalpy) return false;
  for (const auto &field : transported_fields_) {
    if (field.role!=BoundaryScalarRole::species) continue;
    bool found=false;
    for (const auto &span : spans_)
      if (span.face==selected && span.stage==BoundaryStage::scalar && span.field==field.field)
        found=span.relation==BoundaryRelation::dirichlet &&
              (span.value_source==BoundaryValueSource::compiled_scalar ||
               ((plan->metered() || kind==BoundaryKind::velocity_inlet) &&
                span.value_source==BoundaryValueSource::resolved_scalar));
    if (!found) return false;
  }
  return true;
}

Status BoundaryThermophysicalFaceClosure::refresh_inlet_material(
    const BoundaryPlan &boundary,const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport,double pressure_reference,
    ConstFieldView pressure,const BoundaryThermophysicalGhostOutput &output,
    FieldView effective, ConstFieldView outlet_enthalpy,
    Span<const ConstFieldView> outlet_species) noexcept {
  return refresh_inlet_material(boundary, thermodynamics, transport,
      pressure_reference, pressure, output, effective, outlet_enthalpy,
      outlet_species, {});
}

Status BoundaryThermophysicalFaceClosure::refresh_inlet_material(
    const BoundaryPlan &boundary,const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport,double pressure_reference,
    ConstFieldView pressure,const BoundaryThermophysicalGhostOutput &output,
    FieldView effective, ConstFieldView outlet_enthalpy,
    Span<const ConstFieldView> outlet_species,
    Span<double> surface_workspace) noexcept {
  return refresh_inlet_material(boundary, thermodynamics, transport,
      pressure_reference, pressure, output, effective, outlet_enthalpy,
      outlet_species, surface_workspace, {});
}

Status BoundaryThermophysicalFaceClosure::refresh_inlet_material(
    const BoundaryPlan &boundary,const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport,double pressure_reference,
    ConstFieldView pressure,const BoundaryThermophysicalGhostOutput &output,
    FieldView effective, ConstFieldView outlet_enthalpy,
    Span<const ConstFieldView> outlet_species,
    Span<double> surface_workspace,
    const BoundaryThermophysicalSurfaceCache &cache) noexcept {
  const Int3 n=boundary.local_cells(), ghosts=pressure.ghosts;
  if (!finite_positive(pressure_reference) || !valid_scalar_view(pressure,n,ghosts) ||
      thermodynamics.fingerprint()==0U || transport.fingerprint()==0U ||
      thermodynamics.independent_species_count()>kTransportedScalarLimit)
    return {StatusCode::invalid_plan,kClosureInput};
  bool extended_face = boundary.pressure_driven_backflow();
  for (unsigned f=0;f<6 && !extended_face;++f) {
    const BoundaryFacePlan* plan{};
    extended_face=boundary.face(static_cast<CartesianFace>(f),plan) && plan &&
        plan->local_owner && plan->thermal_kind==BoundaryKind::isothermal_wall;
  }
  const bool trace_state = extended_face && outlet_enthalpy.base;
  bool resolved_inlet = false;
  const auto boundary_spans = boundary.spans();
  for (std::size_t index = 0U; index < boundary_spans.size; ++index) {
    const auto& span = boundary_spans.data[index];
    if (span.stage == BoundaryStage::scalar &&
        span.value_source == BoundaryValueSource::resolved_scalar) {
      const BoundaryFacePlan* face = nullptr;
      if (boundary.face(span.face, face) && face && face->local_owner &&
          (face->metered() ||
           face->flow_kind == BoundaryKind::velocity_inlet))
        resolved_inlet = true;
    }
  }
  // Early cold-start material seeding has no primitive trace yet. The later
  // refresh uses the resolved patch values after scalar and h ghost filling.
  const bool resolved_trace_state = resolved_inlet && outlet_enthalpy.base;
  if (trace_state || resolved_trace_state) {
    if (!valid_scalar_view(outlet_enthalpy, n, ghosts) ||
        outlet_species.size != thermodynamics.independent_species_count() ||
        (outlet_species.size && !outlet_species.data))
      return {StatusCode::invalid_plan, kClosureInput};
    for (std::size_t i = 0; i < outlet_species.size; ++i)
      if (!valid_scalar_view(outlet_species.data[i], n, ghosts))
        return {StatusCode::invalid_plan, kClosureInput};
  }
  const std::array<FieldView,9U> fields{output.density,output.temperature,
      output.heat_capacity_cp,output.density_pressure_derivative,
      output.density_enthalpy_derivative,output.molecular_viscosity,
      output.thermal_conductivity,output.conductivity_over_cp,effective};
  for (std::size_t i=0U;i<fields.size();++i) {
    if (fields[i].base==nullptr) continue;
    if (!valid_scalar_view(fields[i],n,ghosts) ||
        detail::field_views_overlap(pressure,as_const(fields[i])))
      return {StatusCode::invalid_plan,kClosureInput};
    if (trace_state || resolved_trace_state) {
      if (detail::field_views_overlap(outlet_enthalpy, as_const(fields[i])))
        return {StatusCode::invalid_plan, kClosureInput};
      for (std::size_t j = 0; j < outlet_species.size; ++j)
        if (detail::field_views_overlap(outlet_species.data[j], as_const(fields[i])))
          return {StatusCode::invalid_plan, kClosureInput};
    }
    for (std::size_t j=0U;j<i;++j)
      if (fields[j].base!=nullptr && detail::field_views_overlap(as_const(fields[j]),as_const(fields[i])))
        return {StatusCode::invalid_plan,kClosureInput};
  }
  if (effective.base!=nullptr && output.molecular_viscosity.base==nullptr)
    return {StatusCode::invalid_plan,kClosureInput};
  std::array<bool,6U> physical{};
  if (!physical_faces(boundary,physical)) return {StatusCode::invalid_plan,kClosureInput};
  std::size_t surface_count{};
  if (surface_workspace.size) {
    const auto aliases = [&](ConstFieldView view) noexcept {
      return detail::field_view_overlaps_storage(view, surface_workspace.data,
                                                surface_workspace.size);
    };
    if (aliases(pressure)) return {StatusCode::invalid_plan, kClosureInput};
    for (const auto field : fields)
      if (field.base && aliases(as_const(field)))
        return {StatusCode::invalid_plan, kClosureInput};
    if (trace_state || resolved_trace_state) {
      if (aliases(outlet_enthalpy)) return {StatusCode::invalid_plan, kClosureInput};
      for (std::size_t i = 0; i < outlet_species.size; ++i)
        if (aliases(outlet_species.data[i]))
          return {StatusCode::invalid_plan, kClosureInput};
    }
    for_each_physical_ghost(n, ghosts, physical, [&](Int3 cell) noexcept {
      if (material_face_cell(boundary,
          BoundaryThermophysicalClosureKind::physical_inlet_face,
          cell, n, trace_state).selected) ++surface_count;
      return Status{};
    });
  }
  const bool staged = surface_count > 0 &&
      surface_count <= surface_workspace.size / fields.size();
  bool reusable = cache.valid() && (trace_state || resolved_trace_state) &&
      cache.certificate_.closure_kind() ==
          BoundaryThermophysicalClosureKind::physical_inlet_face &&
      cache.certificate_.thermodynamics() == thermodynamics.fingerprint() &&
      cache.certificate_.transport() == transport.fingerprint() &&
      !surface_overlap(cache.values_, {surface_workspace.data, surface_workspace.size});
  if (reusable) {
    const auto aliases = [&](ConstFieldView view) noexcept {
      return detail::field_view_overlaps_storage(view, cache.values_.data,
                                                 cache.values_.size);
    };
    reusable = !aliases(pressure) && !aliases(outlet_enthalpy);
    for (const auto field : fields)
      if (field.base && aliases(as_const(field))) reusable = false;
    for (std::size_t i = 0; i < outlet_species.size; ++i)
      if (aliases(outlet_species.data[i])) reusable = false;
  }
  if (reusable) {
    const auto& c = cache.certificate_;
    reusable = c.matches(boundary,
        {c.target_time(), c.geometry(), c.pressure_reference(),
         c.numeric_boundary(), c.phase()},
        {pressure_reference, pressure, outlet_enthalpy, outlet_species,
         cache.density_, BoundaryThermophysicalClosureKind::physical_inlet_face}) &&
        surface_digest(cache.values_) == cache.digest_;
  }
  // The first pass validates the whole surface before any output is changed.
  for (unsigned pass=0U;pass<2U;++pass) {
    std::size_t surface_index{}, physical_index{};
    const Status status=for_each_physical_ghost(n,ghosts,physical,[&](Int3 cell) noexcept {
      const std::size_t cached_index = physical_index++ * kOutputCount;
      const auto trace=material_face_cell(boundary,BoundaryThermophysicalClosureKind::physical_inlet_face,cell,n,trace_state);
      if (!trace.selected) return Status{};
      if (pass && staged) {
        for (std::size_t i = 0; i < fields.size(); ++i)
          if (fields[i].base)
            fields[i].unchecked(cell, 0) =
                surface_workspace.data[surface_index * fields.size() + i];
        ++surface_index;
        return Status{};
      }
      const auto publish = [&](const std::array<double, 9>& values) noexcept {
        for (std::size_t i = 0; i < fields.size(); ++i) {
          if (!std::isfinite(values[i]))
            return Status{StatusCode::numerical_failure, kClosureState};
          if (pass && fields[i].base) fields[i].unchecked(cell, 0) = values[i];
        }
        if (staged) {
          std::copy(values.begin(), values.end(),
              surface_workspace.data + surface_index * fields.size());
          ++surface_index;
        }
        return Status{};
      };
      const auto owner=trace.owner;
      if (owner.x<0 || owner.y<0 || owner.z<0 || owner.x>=n.x || owner.y>=n.y || owner.z>=n.z)
        return Status{StatusCode::invalid_plan,kClosureInput};
      const auto publish_material = [&](std::array<double, kOutputCount> material) noexcept {
        double mu_effective = material[5];
        if (effective.base) {
          const double turbulent = effective.unchecked(owner, 0) -
              output.molecular_viscosity.unchecked(owner, 0);
          if (!std::isfinite(turbulent) || turbulent < 0)
            return Status{StatusCode::numerical_failure, kClosureState};
          mu_effective += turbulent;
        }
        if (transport.has_effective_enthalpy_transport()) {
          const auto checked = transport.effective_enthalpy_transport(material[5],
              mu_effective, material[2], material[6], material[7]);
          if (!checked) return checked;
        }
        return publish({material[0], material[1], material[2], material[3],
                        material[4], material[5], material[6], material[7],
                        mu_effective});
      };
      if (trace.use_primitive_trace()) {
        std::array<double, kTransportedScalarLimit> composition;
        std::array<double, kOutputCount> material{};
        const BoundaryThermophysicalGhostInput input{pressure_reference, pressure,
            outlet_enthalpy, outlet_species, {},
            BoundaryThermophysicalClosureKind::physical_inlet_face};
        if (reusable) {
          std::copy_n(cache.values_.data + cached_index, kOutputCount, material.begin());
        } else {
          const auto checked = evaluate_cell(boundary, thermodynamics, transport,
                                             input, cell, composition, material);
          if (!checked) return checked;
        }
        return publish_material(material);
      }
      const BoundaryFacePlan *face=nullptr;
      if (!boundary.face(trace.face,face) || face==nullptr ||
          face->flow_parameter>=boundary.temperature_targets().size)
        return Status{StatusCode::invalid_plan,kClosureInput};
      std::array<double,kTransportedScalarLimit> y;
      std::size_t species=0U;
      bool resolved_patch = false;
      const auto* window = boundary.window_state(trace.face,owner);
      if (window && window->species.size()!=thermodynamics.independent_species_count())
        return Status{StatusCode::invalid_plan,kClosureInput};
      const auto transported=boundary.transported_fields();
      const auto spans=boundary.spans();
      for (std::size_t f=0U;f<transported.size;++f) {
        if (transported.data[f].role!=BoundaryScalarRole::species) continue;
        if (species>=thermodynamics.independent_species_count()) return Status{StatusCode::invalid_plan,kClosureInput};
        bool found=false;
        for (std::size_t j=0U;j<spans.size;++j) {
          const auto &span=spans.data[j];
          if (span.face!=trace.face || span.stage!=BoundaryStage::scalar || span.field!=transported.data[f].field) continue;
          if (span.parameter>=boundary.scalar_targets().size) return Status{StatusCode::invalid_plan,kClosureInput};
          if (span.value_source == BoundaryValueSource::resolved_scalar &&
              resolved_trace_state) {
            if (outlet_species.size <= species)
              return Status{StatusCode::invalid_plan,kClosureInput};
            const auto view = outlet_species.data[species];
            y[species] = 0.5*view.unchecked(trace.mirror,0U)+
                         0.5*view.unchecked(owner,0U);
            resolved_patch = true;
          } else {
            y[species] = window ? window->species[species] :
                                  boundary.scalar_targets().data[span.parameter];
          }
          ++species;
          found=true;
          break;
        }
        if (!found) return Status{StatusCode::invalid_plan,kClosureInput};
      }
      if (species!=thermodynamics.independent_species_count()) return Status{StatusCode::invalid_plan,kClosureInput};
      // A resolved inlet has the same h/Y trace as close(). Its pressure must
      // also agree exactly. Compiled-temperature inlets and temperature
      // stencil publication retain their original, distinct evaluation path.
      if (reusable && resolved_patch && !output.temperature.base &&
          pressure_reference + pressure.unchecked(owner, 0) ==
              thermodynamics.eos_pressure(pressure_reference +
                  (0.5 * pressure.unchecked(trace.mirror, 0) +
                   0.5 * pressure.unchecked(owner, 0)))) {
        std::array<double, kOutputCount> material;
        std::copy_n(cache.values_.data + cached_index, kOutputCount, material.begin());
        return publish_material(material);
      }
      double temperature=window ? window->temperature :
          boundary.temperature_targets().data[face->flow_parameter];
      double h=0.0, cp=0.0, gas=0.0;
      Status evaluated{};
      ThermoState thermo;
      const double p = pressure_reference + pressure.unchecked(owner, 0U);
      if (resolved_patch) {
        evaluated = inlet_thermo(thermodynamics, p, outlet_enthalpy, trace,
                                 {y.data(), species}, thermo);
        if (evaluated) temperature = thermo.temperature;
      } else {
        evaluated=thermodynamics.mixture_enthalpy(temperature,{y.data(),species},h,cp,gas);
        if (evaluated) evaluated=thermodynamics.evaluate(p,h,{y.data(),species},{},thermo);
      }
      MolecularTransportState molecular;
      if (evaluated) evaluated=transport.evaluate(temperature,{y.data(),species},molecular);
      if (!evaluated) return evaluated;
      double mu_effective=molecular.viscosity;
      if (effective.base!=nullptr) {
        const double turbulent=effective.unchecked(owner,0U)-output.molecular_viscosity.unchecked(owner,0U);
        if (!std::isfinite(turbulent) || turbulent<0.0) return Status{StatusCode::numerical_failure,kClosureState};
        mu_effective+=turbulent;
      }
      double t_stencil=temperature;
      if (output.temperature.base!=nullptr) {
        const double t_owner=output.temperature.unchecked(owner,0U);
        if (!finite_positive(t_owner)) return Status{StatusCode::numerical_failure,kClosureState};
        t_stencil=2.0*temperature-t_owner;
      }
      double k=molecular.conductivity, gamma=k/thermo.cp;
      if (transport.has_effective_enthalpy_transport()) {
        evaluated=transport.effective_enthalpy_transport(molecular.viscosity,mu_effective,thermo.cp,k,gamma);
        if (!evaluated) return evaluated;
      }
      return publish({thermo.rho,t_stencil,thermo.cp,thermo.drho_dp_hY,
          thermo.drho_dh_pY,molecular.viscosity,k,gamma,mu_effective});
    });
    if (!status) return status;
  }
  return {};
}

bool BoundaryThermophysicalGhostCertificate::valid() const noexcept {
  return collective_semantics_ != 0U && collective_lineage_ != 0U &&
         collective_target_ != 0U && rank_local_lineage_ != 0U &&
         rank_local_binding_ != 0U && consumer_binding_ != 0U &&
         boundary_semantic_ != 0U && boundary_layout_ != 0U &&
         thermodynamics_ != 0U && transport_ != 0U &&
         boundary_revision_ != 0U && target_time_ != 0U && geometry_ != 0U &&
         pressure_reference_ != 0U && numeric_boundary_ != 0U &&
         primitive_digest_ != 0U && density_digest_ != 0U &&
         phase_ != BoundaryThermophysicalGhostPhase::invalid;
}

bool BoundaryThermophysicalGhostCertificate::matches(
    const BoundaryPlan &boundary, BoundaryThermophysicalGhostContext context,
    const BoundaryThermophysicalGhostBinding &binding) const noexcept {
  if (!valid() || !context.valid() || binding.closure_kind!=closure_kind_ ||
      context.numeric_boundary != boundary.revision() ||
      context.geometry != boundary.geometry_fingerprint() ||
      boundary.semantic_fingerprint() != boundary_semantic_ ||
      boundary.local_layout_fingerprint() != boundary_layout_ ||
      boundary.revision() != boundary_revision_ ||
      context.target_time != target_time_ || context.geometry != geometry_ ||
      context.pressure_reference != pressure_reference_ ||
      context.numeric_boundary != numeric_boundary_ || context.phase != phase_ ||
      double_bits(binding.pressure_reference) != pressure_reference_bits_ ||
      binding.pressure_perturbation.field != boundary.pressure_field() ||
      binding.enthalpy.field != boundary.enthalpy_field() ||
      binding.independent_species.size > kTransportedScalarLimit ||
      (binding.independent_species.size != 0U &&
       binding.independent_species.data == nullptr)) {
    return false;
  }
  const Int3 interior = boundary.local_cells();
  const Int3 ghosts = binding.pressure_perturbation.ghosts;
  if (!valid_scalar_view(binding.pressure_perturbation, interior, ghosts) ||
      !valid_scalar_view(binding.enthalpy, interior, ghosts) ||
      !valid_scalar_view(binding.density, interior, ghosts)) {
    return false;
  }
  for (std::size_t species = 0U;
       species < binding.independent_species.size; ++species) {
    if (!valid_scalar_view(binding.independent_species.data[species], interior,
                           ghosts)) {
      return false;
    }
  }
  std::array<bool, 6U> physical{};
  if (!physical_faces(boundary, physical)) return false;
  const ThermophysicalGhostDigests digests = thermophysical_ghost_digests(
      boundary, binding, interior, ghosts, physical);
  return consumer_binding(boundary, binding) == consumer_binding_ &&
         digests.primitive == primitive_digest_ &&
         digests.density == density_digest_;
}

Status BoundaryThermophysicalFaceClosure::close(
    const BoundaryPlan &boundary, const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport,
    const BoundaryThermophysicalGhostInput &input,
    const BoundaryThermophysicalGhostOutput &output,
    BoundaryThermophysicalGhostContext context,
    BoundaryThermophysicalGhostCertificate &certificate) noexcept {
  return close(boundary, thermodynamics, transport, input, output, context,
               certificate, {});
}

Status BoundaryThermophysicalFaceClosure::close(
    const BoundaryPlan &boundary, const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport,
    const BoundaryThermophysicalGhostInput &input,
    const BoundaryThermophysicalGhostOutput &output) noexcept {
  constexpr std::size_t kMaximumAuthorityFields =
      kTransportedScalarLimit + 2U;
  const BoundaryThermophysicalGhostAuthority authority = input.authority;
  if (!authority.valid() ||
      input.independent_species.size > kTransportedScalarLimit ||
      (input.independent_species.size != 0U &&
       input.independent_species.data == nullptr) ||
      authority.fields.size != input.independent_species.size + 2U ||
      !matches_legacy(authority.fields.data[0U],
                      input.pressure_perturbation) ||
      !matches_legacy(authority.fields.data[1U], input.enthalpy)) {
    return {StatusCode::invalid_plan, kClosureInput};
  }
  std::array<BoundaryGhostFieldAuthority, kMaximumAuthorityFields>
      exact_authorities{};
  exact_authorities[0U] =
      make_boundary_ghost_field_authority(input.pressure_perturbation);
  exact_authorities[1U] =
      make_boundary_ghost_field_authority(input.enthalpy);
  for (std::size_t species = 0U; species < input.independent_species.size;
       ++species) {
    const ConstFieldView view = input.independent_species.data[species];
    if (!matches_legacy(authority.fields.data[species + 2U], view)) {
      return {StatusCode::invalid_plan, kClosureInput};
    }
    exact_authorities[species + 2U] =
        make_boundary_ghost_field_authority(view);
  }
  BoundaryThermophysicalGhostInput certified_input = input;
  certified_input.authority.fields = {
      exact_authorities.data(), input.independent_species.size + 2U};
  BoundaryThermophysicalGhostCertificate ignored;
  return close(boundary, thermodynamics, transport, certified_input, output,
               {input.pressure_perturbation.revision,
                boundary.geometry_fingerprint(), authority.producer,
                boundary.revision(),
                BoundaryThermophysicalGhostPhase::terminal},
               ignored);
}

Status BoundaryThermophysicalFaceClosure::close(
    const BoundaryPlan &boundary, const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport,
    const BoundaryThermophysicalGhostInput &input,
    const BoundaryThermophysicalGhostOutput &output,
    BoundaryThermophysicalGhostContext context,
    BoundaryThermophysicalGhostCertificate &certificate,
    Span<double> surface_workspace) noexcept {
  certificate = {};
  const BoundaryThermophysicalGhostAuthority authority = input.authority;
  const Int3 interior = boundary.local_cells();
  const Int3 ghosts = authority.ghosts;
  if (boundary.semantic_fingerprint() == 0U ||
      (input.closure_kind!=BoundaryThermophysicalClosureKind::ghost_state &&
       input.closure_kind!=BoundaryThermophysicalClosureKind::physical_inlet_face) ||
      boundary.local_layout_fingerprint() == 0U ||
      thermodynamics.fingerprint() == 0U || transport.fingerprint() == 0U ||
      !context.valid() || context.numeric_boundary != boundary.revision() ||
      context.geometry != boundary.geometry_fingerprint() ||
      !authority.valid() || authority.boundary != boundary.revision() ||
      authority.boundary_layout != boundary.local_layout_fingerprint() ||
      !same(authority.interior, interior) ||
      authority.fields.size != input.independent_species.size + 2U ||
      input.independent_species.size > kTransportedScalarLimit ||
      (input.independent_species.size != 0U &&
       input.independent_species.data == nullptr) ||
      input.independent_species.size !=
          thermodynamics.independent_species_count() ||
      input.pressure_perturbation.field != boundary.pressure_field() ||
      input.enthalpy.field != boundary.enthalpy_field() ||
      ghosts.x < static_cast<std::int32_t>(boundary.required_ghost_width()) ||
      ghosts.y < static_cast<std::int32_t>(boundary.required_ghost_width()) ||
      ghosts.z < static_cast<std::int32_t>(boundary.required_ghost_width()) ||
      ghosts.x > UINT8_MAX || ghosts.y > UINT8_MAX || ghosts.z > UINT8_MAX ||
      authority.reach <
          static_cast<std::uint8_t>(std::max({ghosts.x, ghosts.y, ghosts.z})) ||
      !valid_scalar_view(input.pressure_perturbation, interior, ghosts) ||
      !valid_scalar_view(input.enthalpy, interior, ghosts) ||
      !matches(authority.fields.data[0U], input.pressure_perturbation) ||
      !matches(authority.fields.data[1U], input.enthalpy)) {
    return {StatusCode::invalid_plan, kClosureInput};
  }

  std::size_t expected_species = 0U;
  const Span<const BoundaryTransportedField> transported =
      boundary.transported_fields();
  for (std::size_t field = 0U; field < transported.size; ++field) {
    if (transported.data[field].role != BoundaryScalarRole::species) continue;
    if (expected_species >= input.independent_species.size ||
        transported.data[field].field !=
            input.independent_species.data[expected_species].field) {
      return {StatusCode::invalid_plan, kClosureInput};
    }
    ++expected_species;
  }
  if (expected_species != input.independent_species.size) {
    return {StatusCode::invalid_plan, kClosureInput};
  }

  for (std::size_t species = 0U; species < input.independent_species.size;
       ++species) {
    const ConstFieldView view = input.independent_species.data[species];
    if (!valid_scalar_view(view, interior, ghosts) ||
        !matches(authority.fields.data[species + 2U], view)) {
      return {StatusCode::invalid_plan, kClosureInput};
    }
    if (view.field == input.pressure_perturbation.field ||
        view.field == input.enthalpy.field ||
        detail::field_views_overlap(view, input.pressure_perturbation) ||
        detail::field_views_overlap(view, input.enthalpy)) {
      return {StatusCode::invalid_plan, kClosureInput};
    }
    for (std::size_t prior = 0U; prior < species; ++prior) {
      if (view.field == input.independent_species.data[prior].field ||
          detail::field_views_overlap(view,
                                      input.independent_species.data[prior])) {
        return {StatusCode::invalid_plan, kClosureInput};
      }
    }
  }
  if (input.pressure_perturbation.field == input.enthalpy.field ||
      detail::field_views_overlap(input.pressure_perturbation,
                                  input.enthalpy)) {
    return {StatusCode::invalid_plan, kClosureInput};
  }

  const std::array<FieldView, kOutputCount> outputs{
      output.density,
      output.temperature,
      output.heat_capacity_cp,
      output.density_pressure_derivative,
      output.density_enthalpy_derivative,
      output.molecular_viscosity,
      output.thermal_conductivity,
      output.conductivity_over_cp};
  for (std::size_t index = 0U; index < outputs.size(); ++index) {
    const FieldView view = outputs[index];
    if (!valid_scalar_view(view, interior, ghosts) ||
        !distinct_field(view.field, input.pressure_perturbation, input.enthalpy,
                        input.independent_species) ||
        detail::field_views_overlap(as_const(view),
                                    input.pressure_perturbation) ||
        detail::field_views_overlap(as_const(view), input.enthalpy)) {
      return {StatusCode::invalid_plan, kClosureInput};
    }
    for (std::size_t species = 0U; species < input.independent_species.size;
         ++species) {
      if (detail::field_views_overlap(
              as_const(view), input.independent_species.data[species])) {
        return {StatusCode::invalid_plan, kClosureInput};
      }
    }
    for (std::size_t prior = 0U; prior < index; ++prior) {
      if (view.field == outputs[prior].field ||
          detail::field_views_overlap(as_const(view),
                                      as_const(outputs[prior]))) {
        return {StatusCode::invalid_plan, kClosureInput};
      }
    }
  }

  std::array<bool, 6U> physical{};
  if (!physical_faces(boundary, physical))
    return {StatusCode::invalid_plan, kClosureInput};

  std::array<double, kTransportedScalarLimit> composition;
  // Keep the validated surface results until publication. Inputs and outputs
  // are disjoint, so recomputing EOS/transport in the write pass would repeat
  // exactly the same work. The surface-only staging preserves all-or-nothing
  // output and certificate publication, including a failure at the last ghost.
  std::size_t surface_count{};
  if (surface_workspace.size) {
    const auto aliases = [&](ConstFieldView view) noexcept {
      return detail::field_view_overlaps_storage(view, surface_workspace.data,
                                                surface_workspace.size);
    };
    if (aliases(input.pressure_perturbation) || aliases(input.enthalpy))
      return {StatusCode::invalid_plan, kClosureInput};
    for (const auto view : outputs)
      if (aliases(as_const(view))) return {StatusCode::invalid_plan, kClosureInput};
    for (std::size_t j = 0; j < input.independent_species.size; ++j)
      if (aliases(input.independent_species.data[j]))
        return {StatusCode::invalid_plan, kClosureInput};
    for_each_physical_ghost(interior, ghosts, physical, [&](Int3) noexcept {
      ++surface_count;
      return Status{};
    });
  }
  const bool staged = surface_count > 0 &&
      surface_count <= surface_workspace.size / kOutputCount;
  std::array<double, kOutputCount> values{};
  std::size_t surface_index{};
  Status pass = for_each_physical_ghost(
      interior, ghosts, physical, [&](Int3 cell) noexcept {
        const auto status = evaluate_cell(boundary, thermodynamics, transport,
                                          input, cell, composition, values);
        if (status && staged) {
          std::copy(values.begin(), values.end(),
                    surface_workspace.data + surface_index * kOutputCount);
          ++surface_index;
        }
        return status;
      });
  if (!pass) return pass;
  const BoundaryThermophysicalGhostBinding binding{
      input.pressure_reference, input.pressure_perturbation, input.enthalpy,
      input.independent_species, as_const(output.density), input.closure_kind};
  ThermophysicalGhostDigests digests;
  surface_index = 0U;
  pass = for_each_physical_ghost(
      interior, ghosts, physical, [&](Int3 cell) noexcept {
        if (staged) {
          std::copy_n(surface_workspace.data + surface_index * kOutputCount,
                      kOutputCount, values.begin());
          ++surface_index;
        } else {
          const auto status = evaluate_cell(boundary, thermodynamics, transport,
                                            input, cell, composition, values);
          if (!status) return status;
        }
        for (std::size_t field = 0U; field < outputs.size(); ++field) {
          outputs[field].unchecked(cell, 0U) = values[field];
        }
        mix_ghost_digests(boundary, digests, binding, cell);
        return Status{};
      });
  if (!pass) return pass;
  const std::uint64_t primitive = nonzero(digests.primitive);
  const std::uint64_t density = nonzero(digests.density);
  std::uint64_t semantics = kFnvOffset;
  semantics = hash_mix(semantics, UINT64_C(0x425447484f535431));
  if (input.closure_kind==BoundaryThermophysicalClosureKind::physical_inlet_face)
    semantics=hash_mix(semantics,UINT64_C(0x494e4c4554464331));
  semantics = hash_mix(semantics, boundary.semantic_fingerprint());
  semantics = hash_mix(semantics, thermodynamics.fingerprint());
  semantics = hash_mix(semantics, transport.fingerprint());
  semantics = hash_mix(semantics, boundary.pressure_field());
  semantics = hash_mix(semantics, boundary.enthalpy_field());
  semantics = hash_mix(semantics, input.independent_species.size);
  semantics = hash_mix(semantics, boundary.required_ghost_width());
  for (std::size_t species = 0U;
       species < input.independent_species.size; ++species) {
    semantics =
        hash_mix(semantics, input.independent_species.data[species].field);
  }
  semantics = nonzero(semantics);
  std::uint64_t lineage = kFnvOffset;
  lineage = hash_mix(lineage, semantics);
  lineage = hash_mix(lineage, boundary.revision());
  lineage = hash_mix(lineage, context.target_time);
  lineage = hash_mix(lineage, context.geometry);
  // PressureReferenceCertificate::pressure_reference includes the
  // rank-local predictor state.  Its exact value belongs to the local
  // binding below; the collective target certifies only its presence and the
  // globally shared binary64 pressure_reference value.
  lineage = hash_mix(lineage, context.pressure_reference != 0U);
  lineage = hash_mix(lineage, context.numeric_boundary);
  lineage = hash_mix(lineage, double_bits(input.pressure_reference));
  lineage = nonzero(lineage);
  std::uint64_t target = kFnvOffset;
  target = hash_mix(target, lineage);
  target = hash_mix(target, static_cast<std::uint8_t>(context.phase));
  target = nonzero(target);
  const std::uint64_t consumer = consumer_binding(boundary, binding);
  std::uint64_t local_lineage = kFnvOffset;
  local_lineage = hash_mix(local_lineage, lineage);
  local_lineage =
      hash_mix(local_lineage, boundary.local_layout_fingerprint());
  local_lineage = mix_int3(local_lineage, authority.interior);
  local_lineage = mix_int3(local_lineage, authority.ghosts);
  local_lineage = hash_mix(local_lineage, authority.reach);
  local_lineage = hash_mix(local_lineage, context.pressure_reference);
  local_lineage =
      mix_view_storage_lineage(local_lineage, binding.pressure_perturbation);
  local_lineage =
      mix_view_storage_lineage(local_lineage, binding.enthalpy);
  for (std::size_t species = 0U;
       species < binding.independent_species.size; ++species) {
    local_lineage = mix_view_storage_lineage(
        local_lineage, binding.independent_species.data[species]);
  }
  local_lineage = mix_view_storage_lineage(local_lineage, binding.density);
  local_lineage = nonzero(local_lineage);
  std::uint64_t local = kFnvOffset;
  local = hash_mix(local, local_lineage);
  local = hash_mix(local, target);
  local = hash_mix(local, authority.producer);
  local = hash_mix(local, consumer);
  local = hash_mix(local, primitive);
  local = hash_mix(local, density);
  local = nonzero(local);
  BoundaryThermophysicalGhostCertificate candidate;
  candidate.collective_semantics_ = semantics;
  candidate.collective_lineage_ = lineage;
  candidate.collective_target_ = target;
  candidate.rank_local_lineage_ = local_lineage;
  candidate.rank_local_binding_ = local;
  candidate.consumer_binding_ = consumer;
  candidate.boundary_semantic_ = boundary.semantic_fingerprint();
  candidate.boundary_layout_ = boundary.local_layout_fingerprint();
  candidate.thermodynamics_ = thermodynamics.fingerprint();
  candidate.transport_ = transport.fingerprint();
  candidate.boundary_revision_ = boundary.revision();
  candidate.target_time_ = context.target_time;
  candidate.geometry_ = context.geometry;
  candidate.pressure_reference_ = context.pressure_reference;
  candidate.numeric_boundary_ = context.numeric_boundary;
  candidate.pressure_reference_bits_ = double_bits(input.pressure_reference);
  candidate.primitive_digest_ = primitive;
  candidate.density_digest_ = density;
  candidate.phase_ = context.phase;
  candidate.closure_kind_ = input.closure_kind;
  certificate = candidate;
  return {};
}

Status BoundaryThermophysicalFaceClosure::close(
    const BoundaryPlan &boundary, const ThermodynamicsPlan &thermodynamics,
    const TransportPlan &transport, const BoundaryThermophysicalGhostInput &input,
    const BoundaryThermophysicalGhostOutput &output,
    BoundaryThermophysicalGhostContext context,
    BoundaryThermophysicalGhostCertificate &certificate,
    Span<double> surface_workspace,
    BoundaryThermophysicalSurfaceCache &cache) noexcept {
  cache = {};
  const auto status = close(boundary, thermodynamics, transport, input, output,
                             context, certificate, surface_workspace);
  if (!status || input.closure_kind !=
                     BoundaryThermophysicalClosureKind::physical_inlet_face ||
      !surface_workspace.size) return status;
  std::array<bool, 6U> physical{};
  physical_faces(boundary, physical);  // Already validated by close().
  std::size_t count{};
  for_each_physical_ghost(boundary.local_cells(), input.enthalpy.ghosts, physical,
      [&](Int3) noexcept { ++count; return Status{}; });
  if (count && count <= surface_workspace.size / kOutputCount) {
    cache.certificate_ = certificate;
    cache.density_ = as_const(output.density);
    cache.values_ = {surface_workspace.data, count * kOutputCount};
    cache.digest_ = surface_digest(cache.values_);
  }
  return status;
}

}  // namespace hundun
